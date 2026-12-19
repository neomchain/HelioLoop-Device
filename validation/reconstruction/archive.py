"""Recheck archived observations using the authors' original RAR and bsdtar."""

import argparse
import hashlib
import io
import json
import subprocess
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

from validation.tandem.diagnose import ROOT, source

from .check import EVIDENCE, RS, grid_error

SHA256 = "e753ba33be044ddcf50e660acceee7fff65b41661080094a46d7c1e2a98eb2e0"


def structure(raw):
    """Inspect active SCAPS fields, ignoring historical comments."""
    lines = raw.decode("latin1").splitlines()

    def fields(label):
        return [s.split(":", 1)[1].strip() for s in lines if s.startswith(label + " :")]

    return {
        "layers": fields("name"),
        "thickness_um": [round(float(s.split()[0]) * 1e6, 6) for s in fields("d")],
        "active_Rs_ohm_cm2": (
            float(fields("Rs [Ohm.m2]")[0]) * 1e4
            if fields("Series resistance")[0].startswith("1")
            else 0.0
        ),
    }


def workbook(raw, branches):
    """Check every numeric cell and the presence of any formula in stage 6."""
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        sheets = [p for p in z.namelist() if p.startswith("xl/worksheets/sheet")]
        if sheets != ["xl/worksheets/sheet1.xml"]:
            raise ValueError("Unexpected workbook layout")
        xml = ET.fromstring(z.read(sheets[0]))
    values = {
        c.attrib["r"]: float(c.findtext("{*}v"))
        for c in xml.findall(".//{*}c")
        if c.get("t", "n") == "n" and c.find("{*}v") is not None
    }
    expected = {}
    for (i, v), (vc, ic) in zip(branches, ("CD", "GH")):
        for row, (voltage, current) in enumerate(zip(v[::-1], i[::-1]), 4):
            expected[vc + str(row)] = voltage
            expected[ic + str(row)] = current
    return {
        "numeric_cells": len(values),
        "identical_binary64_to_csv": values == expected,
        "formula_count": len(xml.findall(".//{*}f")),
    }


def inspect(path, tar):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected Mendeley v1 RAR, SHA-256 " + SHA256)

    def read(name):
        return subprocess.check_output([tar, "-xOf", str(path), "*/" + name])

    for filename in ("JV_Top_and_ bottom_subcell.csv", "JV_tandem_interpolated.txt"):
        if read(filename) != (ROOT / filename).read_bytes():
            raise ValueError(f"Repository sample differs from archive: {filename}")
    branches, current, voltage = source()
    result = {"source_rar_sha256": SHA256}
    # The standalone exports begin at 0.54 and 0.20 V on the internal grid.
    for cell, start, r, material in (
        ("Top", 27, RS[0], "Perovskite"),
        ("Bottom", 10, RS[1], "Silicon"),
    ):
        key = f"{material} {cell} subcell.def"
        result[key] = structure(read(key))
        name = f"JV_{cell}_subcell.txt"
        v, i = np.loadtxt(io.BytesIO(read(name)), skiprows=3, unpack=True)
        result[name] = {"points": len(i), "grid_max_error_uV": grid_error(i, v, r, start)}

    key = "JV_Top_and_ bottom_subcell.xlsx"
    result[key] = workbook(read(key), branches)
    key = "Matched current density.csv"
    match = np.genfromtxt(io.BytesIO(read(key)), delimiter=",", skip_header=3)
    result[key] = {
        "top_250_nm_mA_cm2": float(match[match[:, 1] == 250, 2].item()),
        "bottom_130_um_mA_cm2": float(match[match[:, 3] == 130, 4].item()),
    }

    key = "PV_tandem_curve.txt"
    data = [s for s in read(key).splitlines()[3:] if not s.startswith(b"--")]
    vp, power = np.loadtxt(data, unpack=True)
    result[key] = {
        "points": len(vp),
        "same_voltages": np.array_equal(vp, voltage),
        "max_abs_difference_from_IV_mW_cm2": round(
            float(max(abs(power - voltage * current))), 9
        ),
        "peak_mW_cm2": float(max(power)),
    }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rar", type=Path)
    parser.add_argument("--tar", default="tar", help="RAR-capable bsdtar executable")
    args = parser.parse_args()
    result = inspect(args.rar, args.tar)
    print(json.dumps(result, indent=2, allow_nan=False))
    if result != json.loads(EVIDENCE.read_text(encoding="utf8")):
        raise SystemExit("Archive observations differ from archive.json")
