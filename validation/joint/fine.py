"""Separate interface and terminal slope precision from grid error."""

import json

import numpy as np

from .run import BIAS, HERE, LIGHT, LIMITS, point, project, signals

PLAN = json.loads((HERE / "fine_criteria.json").read_text(encoding="utf8"))


def observe(cells):
    p = project(cells)
    record, values = point(p)
    d, s, _, y, _ = signals(p)
    traces = []
    for h in PLAN["step_V"]:
        j = np.array(
            [d.currents(d.solve(BIAS + i * h, LIGHT, s)) for i in (-2, -1, 1, 2)]
        )
        coeff = np.array([1, -8, 8, -1]) / (12 * h)
        slope = coeff @ j
        relative = abs(slope - y[0]) / abs(y[0])
        idx = np.array([0, d.faces[0], -1])
        traces.append(
            {
                "step_V": h,
                "left_interface_right_relative": relative[idx].tolist(),
                "max_relative": float(max(relative)),
                "relative_bound_from_current_spread": float(
                    np.dot(abs(coeff), np.ptp(j, axis=1)) / abs(y[0])
                ),
                "all_three_pass": bool(
                    max(relative[idx]) <= LIMITS["DC_derivative_relative"]
                ),
                "interface_pass": bool(
                    relative[d.faces[0]] <= LIMITS["DC_derivative_relative"]
                ),
            }
        )
    return {"full": record, "slopes": traces}, values


def evaluate():
    records, values = zip(*(observe(c) for c in PLAN["mesh"]))
    changes = abs(np.diff(np.array(values), axis=0))
    worst = float(
        max(
            changes[-1]
            / np.maximum(abs(values[-1]), LIMITS["minimum_current_scale_A_cm2"])
        )
    )
    ratio = float(np.min(changes[:-1] / changes[1:]))
    return {
        "meshes": dict(zip(map(str, PLAN["mesh"]), records)),
        "fine_step": worst,
        "minimum_ratio": ratio,
        "steps_J_and_Y": changes.tolist(),
        "tests": {
            "step": worst <= LIMITS["fine_step_max_relative"],
            "ratio": ratio >= LIMITS["mesh_min_step_ratio"],
            "full": all(all(r["full"]["tests"].values()) for r in records),
            "three_locations": all(
                t["all_three_pass"] for r in records for t in r["slopes"]
            ),
            "interface": all(t["interface_pass"] for r in records for t in r["slopes"]),
        },
    }


if __name__ == "__main__":
    result = evaluate()
    print(json.dumps(result, allow_nan=False, indent=2))
    raise SystemExit(int(not all(result["tests"].values())))
