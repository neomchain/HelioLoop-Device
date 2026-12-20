"""Conditional checks on published tandem EQE and independent J-V scans."""

import csv
import json
from hashlib import sha256

import numpy as np
from scipy.constants import elementary_charge as Q

from helioloop_device import metrics, standard_spectrum

from .extract import HERE, RANGES

LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))
DIGEST = "6e39957ecfbe29cad81b057cab0a4b5be294dc6ff8a7ecc45e9e49e330f498c7"


def curves():
    source = (HERE / "curves.csv").read_text(encoding="utf8")
    if sha256(source.encode()).hexdigest() != DIGEST:
        raise ValueError("Spectral source table changed")
    table = list(csv.DictReader(source.splitlines()))
    for _, _, _, start, stop, key in RANGES:
        rows = [r for r in table if r["curve"] == key]
        if [int(r["row"]) for r in rows] != list(range(start, stop + 1)):
            raise ValueError("Incomplete source range")
        x, y = np.asarray([[float(r["x"]), float(r["y"])] for r in rows]).T
        if np.all(np.diff(x) < 0):
            x, y = x[::-1], y[::-1]
        if not np.all(np.isfinite([x, y])) or not np.all(np.diff(x) > 0):
            raise ValueError("Invalid or multivalued trace")
        yield key, x, y


def collect(x, y):
    wl, photons = np.asarray(standard_spectrum()).T
    percent = bool(max(y) > 2)
    eqe = y / (100 if percent else 1)
    sampled = np.interp(wl, x, eqe, left=0, right=0)
    return {
        "J_mA_cm2": float(1000 * Q * np.dot(photons, sampled)),
        "outside_support_if_unity_mA_cm2": float(
            1000 * Q * photons[(wl < x[0]) | (wl > x[-1])].sum()
        ),
        "support_nm": [float(x[0]), float(x[-1])],
        "assumed_percent": percent,
        "out_of_range": int(np.sum((eqe < 0) | (eqe > 1))),
    }


def operating_points(x, y):
    if not x[0] <= 0 <= x[-1]:
        raise ValueError("Cannot interpolate short circuit")
    delivered = np.interp(0, x, y) > 0
    m = metrics(np.column_stack((x, y * (-1 if delivered else 1) * 1e-3)), 0)
    return {
        "Jsc_mA_cm2": m["Jsc_A_cm2"] * 1000,
        "Voc_V": m["Voc_V"],
        "Pmax_mW_cm2": m["Pmp_W_cm2"] * 1000,
        "FF_percent": m["FF"] * 100,
        "current_positive_at_zero": bool(delivered),
    }


def evaluate():
    iv, eqe = {}, {}
    for name, x, y in curves():
        if name.startswith("eqe_"):
            eqe[name] = collect(x, y)
        else:
            iv[name] = operating_points(x, y)
    tests = {}
    for key, inputs in {
        "scan_ab": ["eqe_si", "eqe_pvsk"],
        "scan_cd": ["eqe_si", "eqe_pvsk"],
        "cise_top": ["eqe_acigs"],
        "cise_alone": ["eqe_cise_alone"],
        "cise_bottom": ["eqe_cise_bottom"],
    }.items():
        prediction = min(eqe[t]["J_mA_cm2"] for t in inputs)
        error = prediction - iv[key]["Jsc_mA_cm2"]
        tests[key] = {
            "sources": inputs,
            "predicted_mA_cm2": prediction,
            "difference_mA_cm2": error,
            "numerical_pass": abs(error) <= LIMITS["Jsc_absolute_mA_cm2"],
        }
    sums = {
        key: iv[key + "_top"]["Pmax_mW_cm2"] + iv[key + "_bottom"]["Pmax_mW_cm2"]
        for key in ("si", "cise")
    }
    return {
        "source_sha256_LF": DIGEST,
        "iv": iv,
        "eqe": eqe,
        "tests": tests,
        "four_terminal_sums_mW_cm2": sums,
        "all_numerical": all(t["numerical_pass"] for t in tests.values()),
        "provenance_gaps": [
            "scan_ab and scan_cd topology, spectral calibration and association with Fig.4D are unconfirmed",
            "CISe filtered EQE is estimated from transmission, not measured independently",
            "Shared aperture and time-matched calibration of the separate 4T scans are unverified",
        ],
    }


if __name__ == "__main__":
    result = evaluate()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(
        int(not result["all_numerical"] or bool(result["provenance_gaps"]))
    )
