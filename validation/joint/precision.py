"""Test contact-current resolution without modifying the reference solver outputs."""

import json

import numpy as np

from helioloop_device.engine import Q

from .fine import PLAN
from .run import BIAS, HERE, LIGHT, LIMITS, project, signals

RULES = json.loads((HERE / "precision_criteria.json").read_text(encoding="utf8"))
MODES = ("raw_A_cm2", "rounded_A_cm2", "linearized_A_cm2")


def sample(d, s, y, h):
    rows = []
    charges, electrons, holes = [], [], []
    for i in (-2, -1, 1, 2):
        state = d.solve(BIAS + i * h, LIGHT, s)
        rows.append(d.current_precision(state))
        detail = {}
        n, p, jn, jp, r = d.fields(state.variables, detail)
        source = Q * d.width[1:-1] * (r[1:-1] - LIGHT * d.generation[1:-1])
        electrons.append(max(abs(np.diff(jn) - source)))
        holes.append(max(abs(np.diff(jp) + source)))
        rho = p - n + d.doping + d.fixed_charge + detail["interface_charge_cm3"]
        field = d.flux_factor * np.diff(state.variables[::3])
        charges.append(abs(field[-1] - field[0] + Q * (rho @ d.width)))
    coeff = np.array([1, -8, 8, -1]) / (12 * h)
    slopes = {}
    for name in MODES:
        diff = coeff @ np.array([row[name] for row in rows])
        err = abs(diff / y - 1)
        slopes[name] = {
            "max_relative": float(max(err)),
            "right_relative": float(err[-1]),
        }
    change = max(max(abs(row[MODES[0]] - row[MODES[2]])) for row in rows)
    residual = max(row["scaled_linear_residual"] for row in rows)
    spread = max(np.ptp(row[MODES[2]]) for row in rows)
    return {
        "step_V": h,
        "slopes": slopes,
        "max_linear_residual": residual,
        "max_change_A_cm2": float(change),
        "max_spread_A_cm2": float(spread),
        "raw_perturbed_gauss_C_cm2": float(max(charges)),
        "raw_perturbed_electron_A_cm2": float(max(electrons)),
        "raw_perturbed_hole_A_cm2": float(max(holes)),
        "max_step_thermal": max(row["step_thermal"] for row in rows),
        "passed": bool(
            slopes[MODES[2]]["max_relative"] <= LIMITS["DC_derivative_relative"]
            and max(change, spread) <= LIMITS["continuity_A_cm2"]
            and max(*electrons, *holes) <= LIMITS["continuity_A_cm2"]
            and max(charges) <= LIMITS["max_net_gauss_C_cm2"]
            and residual <= RULES["maximum_linearized_residual_over_row_norm"]
        ),
    }


def evaluate():
    results = {}
    for cells in RULES["meshes"]:
        d, s, _, y, _ = signals(project(cells))
        results[str(cells)] = [sample(d, s, y[0], h) for h in PLAN["step_V"]]
    return results


if __name__ == "__main__":
    result = evaluate()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(
        int(not all(r["passed"] for runs in result.values() for r in runs))
    )
