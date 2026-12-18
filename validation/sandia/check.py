"""Recompute laboratory PV module operating points from CC BY 4.0 flash traces."""

import csv
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from helioloop_device import metrics

HERE = Path(__file__).resolve().parent

# Fixed absolute tolerances before first run. FF is in percentage points.
BOUNDS = {
    "Isc_A": 0.025,
    "Voc_V": 0.06,
    "Imp_A": 0.12,
    "Vmp_V": 0.5,
    "Pmp_W": 2.0,
    "FF_pct": 0.5,
}


def prepare(metadata, archive, destination):
    """Recreate the three raw fixtures and source manifest from the OEDI downloads."""
    destination = Path(destination)
    destination.mkdir(exist_ok=True, parents=True)
    source = {
        "collection": "https://data.openei.org/submissions/8378",
        "license": "https://creativecommons.org/licenses/by/4.0/",
        "metadata_sha256": sha256(Path(metadata).read_bytes()).hexdigest(),
        "archive_sha256": sha256(Path(archive).read_bytes()).hexdigest(),
        "records": [],
    }
    names = ("Isc_(A)", "Voc_(V)", "Imp_(A)", "Vmp_(V)", "Pmp_(W)", "FF_(percent)")
    with Path(metadata).open(encoding="utf-8-sig") as f, ZipFile(archive) as files:
        for i, row in enumerate(csv.DictReader(f)):
            if i == 3:
                break
            member = row["IVPath"].removeprefix("./")
            raw = files.read(member)
            (destination / Path(member).name).write_bytes(raw)
            source["records"].append(
                {
                    "metadata_index": i,
                    "member": member,
                    "sha256": sha256(raw).hexdigest(),
                    "module_area_cm2": float(row["Module_Area_(cm2)"]),
                    "measured_temperature_C": float(row["Measured_Temperature_(C)"]),
                    "lab": {k: float(row[n]) for k, n in zip(BOUNDS, names)},
                }
            )
    (destination / "sources.json").write_text(
        json.dumps(source, indent=2) + "\n", encoding="utf8"
    )


def compute(path, area):
    voltage, current = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(1, 2)).T
    if (
        not np.isfinite([voltage, current]).all()
        or current.min() < 0
        or not np.any(current == 0)
    ):
        raise ValueError("Expect a forward flash trace with exact zero-current samples")
    # Multiple open-circuit readings have a small voltage scatter. Consolidate
    # those readings, then average repeated voltage samples before interpolation.
    voc = np.median(voltage[current == 0])
    keep = (voltage < voc) & (current > 0)
    knots, groups = np.unique(voltage[keep], return_inverse=True)
    avg = np.bincount(groups, weights=current[keep]) / np.bincount(groups)
    curve = np.column_stack([np.r_[knots, voc], -np.r_[avg, 0.0] / area])
    out = metrics(curve, 0.1)
    return (
        {
            "Isc_A": out["Jsc_A_cm2"] * area,
            "Voc_V": out["Voc_V"],
            "Imp_A": out["Jmp_delivered_A_cm2"] * area,
            "Vmp_V": out["Vmp_V"],
            "Pmp_W": out["Pmp_W_cm2"] * area,
            "FF_pct": out["FF"] * 100,
        },
        len(voltage),
        len(curve),
    )


def compare():
    db = json.loads((HERE / "sources.json").read_text(encoding="utf8"))
    result = {"bounds": BOUNDS, "samples": []}
    for row in db["records"]:
        path = HERE / Path(row["member"]).name
        if (
            sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            != row["sha256"]
        ):
            raise ValueError(f"Unexpected data in {path.name}")
        actual, count, knots = compute(path, row["module_area_cm2"])
        errors = {k: abs(actual[k] - row["lab"][k]) for k in BOUNDS}
        result["samples"].append(
            {
                "file": path.name,
                "readings": count,
                "knots": knots,
                "lab": row["lab"],
                "computed": actual,
                "absolute_errors": errors,
                "failures": [
                    key for key, err in errors.items() if not err <= BOUNDS[key]
                ],
            }
        )
    return result


if __name__ == "__main__":
    report = compare()
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(int(any(row["failures"] for row in report["samples"])))
