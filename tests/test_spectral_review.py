"""Independent spectral review. Only the optional script entry reads workbooks."""

import csv
import hashlib
import json
import math
import re
import struct
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from scipy.constants import c, elementary_charge, h
from scipy.integrate import trapezoid

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "validation/spectral"
ASTM = ROOT / "helioloop_device/data/astmg173.csv"


def archive():
    traces = defaultdict(list)
    with (DATA / "curves.csv").open(encoding="utf8", newline="") as stream:
        for r in csv.DictReader(stream):
            traces[r["curve"]].append((int(r["row"]), float(r["x"]), float(r["y"])))
    return traces


def test_xml_pair_digest_and_shared_top_trace():
    traces = archive()
    # Digest generated from numeric pairs in the source workbook XML in key order.
    packed = b"".join(
        struct.pack(">idd", *row) for key in sorted(traces) for row in traces[key]
    )
    assert (
        hashlib.sha256(packed).hexdigest()
        == "f9d9a01dd1ce3c2bd3d1e18020eeb93d811cf19166dffc374eb9b3ea0d890714"
    )
    assert (
        hashlib.sha256(ASTM.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        == "146b900164fb3f9df0b5a517994c37778952b0f4e31f3d04fb0052596043ff5f"
    )
    np.testing.assert_array_equal(
        np.array(traces["si_top"])[:, 1:], np.array(traces["cise_top"])[:, 1:]
    )


def points(v, j):
    if v[1] < v[0]:
        v, j = v[::-1], j[::-1]
    assert np.all(np.diff(v) > 0) and v[0] < 0 < v[-1]
    jsc = np.interp(0, v, j)
    if jsc < 0:
        j = -j
    (k,) = np.flatnonzero((j[1:] < 0) & (j[:-1] > 0))
    voc = (v[k] * j[k + 1] - v[k + 1] * j[k]) / (j[k + 1] - j[k])
    assert voc > 0
    candidates = [0.0, voc] + [x for x in v if 0 < x < voc]
    for a, b, m, n in zip(v, v[1:], j, j[1:]):
        if m > n:
            x = (a * n - b * m) / (2 * (n - m))
            if max(a, 0) < x < min(b, voc):
                candidates.append(x)
    power = max(x * np.interp(x, v, j) for x in candidates)
    return abs(jsc), voc, power


def integrals(w, e):
    # The worksheets report EQE magnitudes on a percent scale.
    s, irradiance = np.loadtxt(ASTM, delimiter=",", skiprows=2, usecols=(0, 2)).T
    assert np.all(np.diff(w) > 0) and np.all(np.diff(s) > 0)
    assert s[0] <= w[0] < w[-1] <= s[-1]
    edges = np.union1d(s[(s >= w[0]) & (s <= w[-1])], w)
    delta = np.diff(edges)

    def f(t):
        x = edges[:-1] + t * delta
        return x * np.interp(x, w, e) * np.interp(x, s, irradiance)

    scale = 1e-12 * elementary_charge / (h * c)
    simpson = scale * math.fsum(delta * (f(0) + 4 * f(0.5) + f(1)) / 6)
    u = 0.5 / math.sqrt(3)
    gauss = scale * math.fsum(delta * (f(0.5 - u) + f(0.5 + u)) / 2)
    assert abs(simpson - gauss) <= 1e-8
    # Reproduce the declared discrete convention separately, including edge bins.
    binned = scale * trapezoid(s * irradiance * np.interp(s, w, e, left=0, right=0), s)
    return gauss, binned


def test_independent_spectral_and_jv_replay():
    from validation.spectral.check import evaluate

    result = evaluate()
    eqe, iv = {}, {}
    for key, rows in archive().items():
        _, x, y = np.array(rows).T
        if key.startswith("eqe_"):
            exact, binned = integrals(x, y)
            eqe[key] = exact
            assert abs(binned - result["eqe"][key]["J_mA_cm2"]) <= 1e-8
            print(key, "continuous", exact, "bins minus continuous", binned - exact)
        else:
            p = points(x, y)
            iv[key] = p[0]
            observed = result["iv"][key]
            np.testing.assert_allclose(
                p,
                [observed[k] for k in ("Jsc_mA_cm2", "Voc_V", "Pmax_mW_cm2")],
                rtol=0,
                atol=1e-8,
            )
    assert set(eqe) == set(result["eqe"]) and set(iv) == set(result["iv"])
    series = min(eqe["eqe_si"], eqe["eqe_pvsk"])
    comparison = {
        "scan_ab": series,
        "scan_cd": series,
        "cise_top": eqe["eqe_acigs"],
        "cise_alone": eqe["eqe_cise_alone"],
        "cise_bottom": eqe["eqe_cise_bottom"],
    }
    assert set(result["tests"]) == set(comparison)
    for key, prediction in comparison.items():
        assert (
            bool(abs(prediction - iv[key]) <= 0.55)
            == result["tests"][key]["numerical_pass"]
        )


def sheet(path, name):
    """Use workbook relationships to locate a sheet independent of file ordering."""
    with ZipFile(path) as z:
        book = ET.fromstring(z.read("xl/workbook.xml"))
        rel = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        (entry,) = [a for a in book.findall(".//{*}sheet") if a.get("name") == name]
        link = next(v for k, v in entry.attrib.items() if k.endswith("}id"))
        target = next(a.attrib["Target"] for a in rel if a.get("Id") == link)
        tree = ET.fromstring(
            z.read(target.lstrip("/") if target.startswith("/") else "xl/" + target)
        )
    rows = defaultdict(dict)
    for cell in tree.findall(".//{*}sheetData/{*}row/{*}c"):
        raw = cell.findtext("{*}v")
        if raw and cell.get("t", "n") == "n":
            col, row = re.fullmatch(r"([A-Z]+)(\d+)", cell.attrib["r"]).groups()
            rows[int(row)][col] = float(raw)
    return rows


def verify_workbooks(paths):
    """Optional direct check, using every complete numeric pair in each column."""
    sources = json.loads((DATA / "sources.json").read_text(encoding="utf8"))
    for path, meta in zip(paths, sources, strict=True):
        if hashlib.sha256(path.read_bytes()).hexdigest() != meta["sha256"]:
            raise ValueError(f"Source mismatch for {meta['name']}")
    assignments = [
        (0, "Fig. 6 b", {"CD": "si_bottom", "EF": "si_top", "GH": "si_alone"}),
        (0, "Fig. 6 c", {"CD": "cise_bottom", "EF": "cise_top", "GH": "cise_alone"}),
        (
            1,
            "Fig. S16 a",
            {"CD": "eqe_acigs", "EF": "eqe_cise_alone", "GH": "eqe_cise_bottom"},
        ),
        (2, "Fig.4C", {"AB": "scan_ab", "CD": "scan_cd"}),
        (2, "Fig.4D", {"AB": "eqe_si", "AC": "eqe_pvsk"}),
    ]
    original = {}
    for i, name, cols in assignments:
        rows = sheet(paths[i], name)
        for (a, b), key in cols.items():
            original[key] = [
                (r, x[a], x[b]) for r, x in rows.items() if a in x and b in x
            ]
    if original != archive():
        raise ValueError("Source pair mismatch")
    print("Complete numeric pairs", sum(map(len, original.values())))
    transmission = {
        r["B"]: r["C"]
        for r in sheet(paths[1], "Fig. S16 b").values()
        if "B" in r and "C" in r
    }
    unfiltered = {w: e for _, w, e in original["eqe_cise_alone"]}
    errors = [
        abs(e - unfiltered[w] * transmission[w] / 100)
        for _, w, e in original["eqe_cise_bottom"]
    ]
    print("Maximum filtered EQE difference in percentage points", max(errors))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbooks", type=Path, nargs=3)
    verify_workbooks(parser.parse_args().workbooks)
