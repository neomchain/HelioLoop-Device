"""Conditional 4T prediction from a standalone bottom trace and filtered light."""

import json

import numpy as np

from .check import HERE, collect, curves, operating_points

PLAN = json.loads((HERE / "superposition_criteria.json").read_text(encoding="utf8"))


def predict(standalone, open_response, filtered_response):
    x, j = standalone
    if np.interp(0, x, j) >= 0:
        raise ValueError("Expected negative delivered current")
    direct = collect(*open_response)["J_mA_cm2"]
    filtered = collect(*filtered_response)["J_mA_cm2"]
    # In this convention J = J_injection - J_photon.
    return x, j + (direct - filtered)


def necessary_shifts(standalone, reference):
    """Post hoc necessary conditions for any constant photocurrent change."""
    x, j = standalone
    limits = PLAN["limits"]
    lo, hi = reference["Voc_V"] + np.array([-1.0, 1.0]) * limits["Voc_V"]
    if not x[0] <= min(0, lo) or not max(0, hi) <= x[-1]:
        raise ValueError("The voltage window must be observed")
    # Include every interior knot so monotonicity is unnecessary.
    root = -np.interp(np.r_[lo, x[(x > lo) & (x < hi)], hi], x, j)
    short = -np.interp(0, x, j) - reference["Jsc_mA_cm2"]
    a, b = short - limits["Jsc_mA_cm2"], short + limits["Jsc_mA_cm2"]
    return {
        "Jsc_interval_mA_cm2": [float(a), float(b)],
        "Voc_interval_mA_cm2": [float(min(root)), float(max(root))],
        "minimum_gap_mA_cm2": float(max(0.0, min(root) - b, a - max(root))),
    }


def evaluate():
    raw = {k: (x, y) for k, x, y in curves()}
    predicted = predict(
        raw["cise_alone"], raw["eqe_cise_alone"], raw["eqe_cise_bottom"]
    )
    observed = raw["cise_bottom"]
    estimate = operating_points(*predicted)
    reference = operating_points(*observed)
    top = operating_points(*raw["cise_top"])["Pmax_mW_cm2"]
    differences = {k: estimate[k] - reference[k] for k in ("Jsc_mA_cm2", "Voc_V")}
    differences["FF_pp"] = estimate["FF_percent"] - reference["FF_percent"]
    # A 1 mW/cm² change corresponds to 1 percentage point at 100 mW/cm².
    differences["PCE_pp"] = estimate["Pmax_mW_cm2"] - reference["Pmax_mW_cm2"]
    stop = min(estimate["Voc_V"], reference["Voc_V"])
    knots = np.unique(np.r_[0, predicted[0], observed[0], stop])
    v = knots[(knots >= 0) & (knots <= stop)]
    delta = np.interp(v, *predicted) - np.interp(v, *observed)
    return {
        "prediction": estimate,
        "observation": reference,
        "constant_shift_conditions": necessary_shifts(raw["cise_alone"], reference),
        "predicted_sum_mW_cm2": top + estimate["Pmax_mW_cm2"],
        "observed_sum_mW_cm2": top + reference["Pmax_mW_cm2"],
        "max_abs_curve_mA_cm2": float(max(abs(delta))),
        "difference": differences,
        "pass": {k: abs(differences[k]) <= v for k, v in PLAN["limits"].items()},
    }


if __name__ == "__main__":
    result = evaluate()
    print(json.dumps(result, allow_nan=False, indent=2))
    raise SystemExit(int(not all(result["pass"].values())))
