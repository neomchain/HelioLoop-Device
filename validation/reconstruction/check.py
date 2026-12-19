"""Read-only diagnostics. The acceptance test remains validation.tandem.check."""

import json
from pathlib import Path

import numpy as np

from validation.tandem.diagnose import CRITERIA, branch_peak, envelope, source

# V + I*Rs = 0 at the first stage-6 point, rounded to one significant
# digit in Rs. These hypotheses do not use the tandem output.
RS = (1.0, 0.1)  # top and bottom, ohm cm²
EVIDENCE = Path(__file__).with_name("archive.json")


def grid_error(current, voltage, resistance, start):
    """Maximum deviation in microvolts from the hypothesized 20 mV sweep."""
    internal = voltage + 1e-3 * resistance * current
    expected = 0.02 * (start + np.arange(current.size))
    return round(float(np.max(np.abs(internal - expected))) * 1e6, 6)


def resistance_bounds(branches, current, voltage):
    """Outer bounds on any additive R in V7 = V6,top + V6,bottom + I R.

    Enclose both V7 minus the unknown monotone voltage sum, and I, then
    divide at all rectangle corners so either sign of resistance is allowed.
    """
    di = CRITERIA["stage7_current_roundoff_mA_cm2"]
    dv = CRITERIA["stage7_voltage_roundoff_V"]
    if np.any(current <= di):
        raise ValueError("Resistance bounds require strictly positive current intervals")
    left, right = current - di, current + di
    low = voltage - dv - sum(envelope(i, u, left)[1] for i, u in branches)
    high = voltage + dv - sum(envelope(i, u, right)[0] for i, u in branches)
    corners = [1000 * v / j for v in (low, high) for j in (left, right)]
    return np.min(corners, axis=0), np.max(corners, axis=0)


def diagnose():
    branches, current, voltage = source()
    peak = int(np.argmax(current * voltage))
    positive = current > 0
    q = current[positive]
    lo, hi = resistance_bounds(branches, q, voltage[positive])
    result = {
        "stage6_grid_max_error_uV": [
            grid_error(i[::-1], v[::-1], r, 0)
            for (i, v), r in zip(branches, RS)
        ],
        "stage6_linear_Jsc_mA_cm2": [
            float(np.interp(0, v[::-1], i[::-1])) for i, v in branches
        ],
        "constant_additive_resistance": {
            "required_min_ohm_cm2": float(lo.max()),
            "min_witness_mA_cm2": float(q[lo.argmax()]),
            "required_max_ohm_cm2": float(hi.min()),
            "max_witness_mA_cm2": float(q[hi.argmin()]),
            "empty_intersection": bool(lo.max() > hi.min()),
        },
    }

    # Sum at every common breakpoint. Adding a linear term commutes
    # with linear interpolation. The internal case omits Joule dissipation.
    knots = np.unique(np.concatenate([i for i, _ in branches]))
    knots = knots[(knots >= 0) & (knots <= min(i[-1] for i, _ in branches))]
    knots = np.union1d(knots, [0.0])
    for name, r in (("terminal", 0.0), ("internal_hypothesis", sum(RS))):
        u = sum(np.interp(knots, i, v) for i, v in branches) + knots * r * 1e-3
        predicted = np.interp(current, knots, u, left=np.nan, right=np.nan)
        error = predicted - voltage
        worst = int(np.argmax(abs(error)))
        result[name] = {
            "linear_max_IV_mW_cm2": branch_peak(knots, u),
            "V_at_archived_peak": float(predicted[peak]),
            "through_archived_peak_RMSE_V": float(np.mean(error[: peak + 1] ** 2) ** 0.5),
            "full_RMSE_V": float(np.mean(error**2) ** 0.5),
            "worst_signed_error_V": float(error[worst]),
            "worst_at_mA_cm2": float(current[worst]),
        }
    return result


if __name__ == "__main__":
    report = {"archived_observations": json.loads(EVIDENCE.read_text(encoding="utf8"))}
    report.update(diagnose())
    print(json.dumps(report, indent=2, allow_nan=False))
