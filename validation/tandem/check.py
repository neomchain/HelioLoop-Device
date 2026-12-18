"""Current matching benchmark against the two published subcell curves."""

import json
from pathlib import Path

import numpy as np

from helioloop_device.analysis import metrics
from helioloop_device.tandem import series_curve

ROOT = Path(__file__).resolve().parent
# Use the original HelioLoop tandem-v1 thresholds. Report full-curve error separately.
LIMITS = {
    "Voc_V": 0.015,
    "Jsc_mA_cm2": 0.55,
    "FF_percent": 1.5,
    "PCE_percent": 0.25,
    "V_RMSE_10_90_V": 0.025,
}
PUBLISHED = {
    "Voc_V": 1.773,
    "Jsc_mA_cm2": 21.567,
    "FF_percent": 85.52,
    "PCE_percent": 32.70,
}


def compare():
    data = np.genfromtxt(
        ROOT / "JV_Top_and_ bottom_subcell.csv",
        delimiter=",",
        skip_header=3,
        usecols=(1, 2, 5, 6),
        encoding="utf-8-sig",
    )
    branches = []
    for branch in (data[:, :2], data[:, 2:]):
        branches.append(branch[np.isfinite(branch).all(axis=1)] * [1.0, -0.001])
    v, j = series_curve(branches).T
    expected_v, delivered = np.loadtxt(
        ROOT / "JV_tandem_interpolated.txt", skiprows=3
    ).T
    expected_j = -0.001 * delivered
    if j[0] > expected_j[-1] or j[-1] < expected_j[0]:
        raise ValueError("Reference comparison requires extrapolation")
    error = np.interp(expected_j, j, v) - expected_v
    queries = np.arange(1, 10) * expected_j[-1] / 10
    delta = np.interp(queries, j, v) - np.interp(
        queries, expected_j[::-1], expected_v[::-1]
    )
    m = metrics(np.c_[v, j], 0.1)
    measured = {
        "Voc_V": m["Voc_V"],
        "Jsc_mA_cm2": m["Jsc_A_cm2"] * 1e3,
        "FF_percent": m["FF"] * 100,
        "PCE_percent": m["PCE_percent"],
        "V_RMSE_10_90_V": float(np.sqrt(np.mean(delta**2))),
    }
    errors = {k: abs(measured[k] - PUBLISHED.get(k, 0.0)) for k in measured}
    return {
        "scope": "Series assembly of stage-6 simulation curves only",
        "measured": measured,
        "absolute_errors": errors,
        "limits": LIMITS,
        "pass_by_quantity": {k: errors[k] <= LIMITS[k] for k in errors},
        "full_curve_points": len(error),
        "full_curve_rmse_V": float(np.sqrt(np.mean(error**2))),
        "full_curve_max_error_V": float(np.max(abs(error))),
    }


if __name__ == "__main__":
    result = compare()
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if all(result["pass_by_quantity"].values()) else 1)
