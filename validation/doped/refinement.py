"""Prospective finer-mesh follow-up. Original 80/160 discrepancies stand."""

import json

import numpy as np

from .check import HERE, fixture_rows
from .frequency import MODES, as_pairs, maximum_relative, simulate

LIMITS = json.loads((HERE / "refinement_criteria.json").read_text(encoding="utf8"))


def evaluate():
    results = {}
    for name, p, work, _, native in fixture_rows():
        if name not in LIMITS["cases"]:
            continue
        traces, spread = simulate(p, work, LIMITS["cells_per_layer"])
        entry = {}
        for col, mode in enumerate(MODES):
            a, b, c = traces[:, :, col]
            first, second = maximum_relative(a, b), maximum_relative(b, c)
            ratio = first / second if first is not None and second else None
            error = maximum_relative(native, c)
            relative_limit = LIMITS[
                "physical_sweep_relative"
                if mode == "physical"
                else "diagnostic_sweep_relative"
            ]
            entry[mode] = {
                "prediction_S_cm2": as_pairs(c),
                "mesh_160_vs_320": first,
                "mesh_320_vs_640": second,
                "ratio": ratio,
                "mesh_pass": bool(
                    second is not None and second <= LIMITS["max_relative_step"]
                ),
                "second_order": bool(
                    ratio is not None
                    and LIMITS["minimum_step_ratio"]
                    <= ratio
                    <= LIMITS["maximum_step_ratio"]
                ),
                "native_error_relative": error,
                "native_error_absolute_S_cm2": float(np.max(np.abs(native - c))),
                "native_pass": bool(error is not None and error <= relative_limit),
                "face_spread_S_cm2": float(spread[col]),
                "face_pass": bool(spread[col] <= LIMITS["face_spread_S_cm2"]),
            }
        results[name] = entry
    if set(results) != set(LIMITS["cases"]):
        raise ValueError("Missing refinement cases")
    return results


if __name__ == "__main__":
    results = evaluate()
    print(json.dumps(results, indent=2, allow_nan=False))
    raise SystemExit(
        int(
            any(
                not record[k]
                for entry in results.values()
                for record in entry.values()
                for k in ("mesh_pass", "second_order", "native_pass", "face_pass")
            )
        )
    )
