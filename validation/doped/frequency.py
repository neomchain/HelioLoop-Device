"""Compare two independently assembled contact laws against every signed native sweep."""

import json
from dataclasses import replace

import numpy as np

from helioloop_device import Device

from ..acprobe.probe import GRID
from ..flux.run import flux_solution
from .check import HERE, fixture_rows, measure

LIMITS = json.loads((HERE / "frequency_criteria.json").read_text(encoding="utf8"))
MODES = ("physical", "fixed_right_hole")


def maximum_relative(a, b):
    """No small-current denominator floor. Undefined relative errors fail."""
    if np.any(b == 0):
        return None
    return float(np.max(abs((a - b) / b)))


def as_pairs(v):
    return np.column_stack((v.real, v.imag)).tolist()


def simulate(p, work, meshes=None):
    series = []
    deviations = []
    for mesh in LIMITS["cells_per_layer"] if meshes is None else meshes:
        device = Device(
            replace(
                p,
                cells_per_layer=mesh,
                left_work_function=work[0],
                right_work_function=work[1],
            )
        )
        state = device.equilibrium()
        # Columns are driven metal and fixed right-hole reservoir, respectively.
        flux = np.array([flux_solution(device, state, f) for f in GRID])
        if not np.all(np.isfinite(flux)):
            raise ArithmeticError("Nonfinite flux")
        series.append(flux[:, 0, :])
        deviations.append(np.max(abs(flux - flux[:, :1, :]), axis=(0, 1)))
    return np.stack(series), np.max(deviations, axis=0)


def evaluate():
    cases = {}
    physical = {}
    for name, p, work, endpoints, y in fixture_rows():
        traces, spread = simulate(p, work)
        physical[name] = traces[-1, :, 0]
        gate = measure(p, work, endpoints, y[-1])
        result = {"native_S_cm2": as_pairs(y)}
        for i, mode in enumerate(MODES):
            prediction = traces[-1, :, i]
            relative = maximum_relative(y, prediction)
            change = maximum_relative(traces[-2, :, i], prediction)
            limits = {
                "sweep": relative is not None
                and relative <= LIMITS["relative_to_prediction"][mode],
                "mesh": change is not None
                and change <= LIMITS["mesh_80_vs_160_relative_to_160"],
                "face": bool(spread[i] <= LIMITS["max_face_deviation_S_cm2"]),
                "endpoint": gate["hypotheses"][mode]["supported_at_both_terminals"],
            }
            result[mode] = {
                "prediction_S_cm2": as_pairs(prediction),
                "absolute_S_cm2": float(max(abs(y - prediction))),
                "relative": relative,
                "mesh_80_vs_160": change,
                "mesh_40_vs_80": maximum_relative(traces[0, :, i], traces[1, :, i]),
                "face_spread_S_cm2": float(spread[i]),
                "tests": limits,
                "supported": all(limits.values()),
            }
        cases[name] = result
    mirrors = {}
    for name, y in physical.items():
        other = physical.get(name + "mirror")
        if other is not None:
            error = maximum_relative(y, other)
            mirrors[name] = {
                "relative": error,
                "passed": error is not None
                and error <= LIMITS["mirror_physical_relative"],
            }
    return {
        "frequency_Hz": GRID.tolist(),
        "cases": cases,
        "mirrors": mirrors,
        "physical_acceptance": all(t["physical"]["supported"] for t in cases.values())
        and all(m["passed"] for m in mirrors.values()),
    }


if __name__ == "__main__":
    result = evaluate()
    print(json.dumps(result, allow_nan=False, indent=2))
    raise SystemExit(0 if result["physical_acceptance"] else 1)
