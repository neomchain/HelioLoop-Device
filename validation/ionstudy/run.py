"""Preserve the original four-cycle miss and test the competing explanations."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from helioloop_device import IonicResponse, simulate_transient
from validation.ions import run as ions
from validation.periodic import run as periodic

from .reference import Slab, insulating

HERE = Path(__file__).resolve().parent
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))
CONTINUOUS = json.loads((HERE / "continuous_criteria.json").read_text(encoding="utf8"))
CONTROL = periodic.PROTOCOL


def pair(y):
    return np.stack([y.real, y.imag], axis=-1).tolist()


def phase(y, ref):
    return float(np.max(np.abs(np.angle(y / ref, deg=True))))


def harmonic(samples, steps):
    """Least squares against sine, cosine and a constant, per whole cycle."""
    angles = 2 * np.pi * np.arange(1, steps + 1) / steps
    vectors = np.column_stack([np.sin(angles), np.cos(angles), np.ones(steps)])
    samples = np.asarray(samples)
    columns = samples.reshape(-1, steps, 2).transpose(1, 0, 2).reshape(steps, -1)
    real, imag, _ = np.linalg.lstsq(vectors, columns, rcond=None)[0]
    return (real + 1j * imag).reshape(-1, 2)


def measured(ac, frequency, cells):
    y, dc, error = ac.response(frequency)
    centroid = (np.arange(cells) + 0.5) @ dc / cells**2
    return [y, centroid], [np.max(abs(ac.inventory @ dc)), error]


def sweep(ac, cells, frequencies, ref):
    samples, checks = zip(*(measured(ac, f, cells) for f in frequencies))
    data = np.array(samples)
    limits = np.max(checks, axis=0)
    err = abs(data / ref - 1)
    return {
        "cells": cells,
        "Y_S_cm2": pair(data[:, 0]),
        "centroid_um_per_V": pair(data[:, 1]),
        "relative_Y": err[:, 0].tolist(),
        "relative_centroid": err[:, 1].tolist(),
        "phase_deg": phase(data[:, 0], ref[:, 0]),
        "oscillating_inventory_per_V": limits[0],
        "terminal_mismatch_S_cm2": limits[1],
    }, data


def blocking():
    config = LIMITS["blocking"]
    frequencies = config["frequency_Hz"]
    ref = np.column_stack(insulating(frequencies))
    grids = []
    for cells in config["cells"]:
        ac = IonicResponse(ions.film(cells), [periodic.ION])
        row, _ = sweep(ac, cells, frequencies, ref)
        grids.append(row)
    minimum = {}
    for key in ("relative_Y", "relative_centroid"):
        errors = np.array([r[key] for r in grids])
        minimum[key] = np.min(np.log2(errors[:-1] / errors[1:]))
    return {
        "frequency_Hz": frequencies,
        "exact_Y_S_cm2": pair(ref[:, 0]),
        "exact_centroid_um_per_V": pair(ref[:, 1]),
        "grids": grids,
        "minimum_order": minimum,
    }


def mixed():
    config = LIMITS["mixed"]
    frequencies = config["frequency_Hz"]
    grids, traces = [], []
    for cells in config["cells"]:
        project = replace(periodic.fixture(True), cells_per_layer=cells)
        ac = IonicResponse(project, [periodic.ION], bias=CONTROL["bias_V"])
        slab = Slab(cells, CONTROL["bias_V"])
        ref = np.array([slab.response(f) for f in frequencies])
        row, data = sweep(ac, cells, frequencies, ref)
        row["slowest_rate_per_s"] = -np.max(slab.poles().real)
        grids.append(row)
        traces.append(data)
    changes = np.abs(np.diff(np.array(traces), axis=0))
    ratio = np.min(changes[:-1] / changes[1:])
    final = np.max(changes[-1] / abs(traces[-1]), axis=0)
    return {
        "frequency_Hz": frequencies,
        "grids": grids,
        "minimum_step_ratio": ratio,
        "last_step_relative_Y": final[0],
        "last_step_relative_centroid": final[1],
    }


def trace(cells, steps):
    config = LIMITS["settling"]
    amp, f, cycles = (config[k] for k in ("amplitude_V", "frequency_Hz", "cycles"))
    hold = np.arange(CONTROL["hold_steps"] + 1) * CONTROL["hold_step_s"]
    k = np.arange(1, steps * cycles + 1)
    time = np.r_[hold, hold[-1] + k / (steps * f)]
    voltage = (
        CONTROL["bias_V"]
        + amp * np.r_[np.zeros(len(hold)), np.sin(2 * np.pi * k / steps)]
    )
    project = replace(periodic.fixture(True), cells_per_layer=cells)
    result = simulate_transient(
        project, time, voltage, 0.0, [periodic.ION], electronic=True
    )
    curves = np.column_stack([result["J_A_cm2"], result["ion_1_centroid_um"]])
    nonlinear = harmonic(curves[len(hold) :], steps) / amp
    slab = Slab(cells, CONTROL["bias_V"])
    samples, predicted = slab.transient(steps, f, cycles)
    linear = harmonic(samples, steps)
    err = np.max(abs(nonlinear / linear - 1), axis=0)
    state_steps = np.diff(nonlinear[:, 1])
    observed = state_steps[-1] / state_steps[-2]
    change = abs(nonlinear[:-1] / nonlinear[1:] - 1)
    return {
        "steps": steps,
        "nonlinear_Y_S_cm2": pair(nonlinear[:, 0]),
        "nonlinear_centroid_um_per_V": pair(nonlinear[:, 1]),
        "linear_Y_S_cm2": pair(linear[:, 0]),
        "linear_centroid_um_per_V": pair(linear[:, 1]),
        "harmonic_Y_relative": err[0],
        "harmonic_centroid_relative": err[1],
        "phase_deg": phase(nonlinear[:, 0], linear[:, 0]),
        "predicted_cycle_decay": predicted,
        "observed_cycle_decay": pair(observed),
        "centroid_decay_error": abs(observed / predicted - 1),
        "last_cycles_Y_relative": change[:, 0].tolist(),
        "last_cycles_state_relative": change[:, 1].tolist(),
        "inventory_relative": np.max(abs(result["ion_1_cm2"] / 1e10 - 1)),
        "face_spread_over_signal": np.max(result["current_spread_A_cm2"])
        / (amp * abs(nonlinear[-1, 0])),
        "preconditioned_centroid_error_um": abs(
            curves[len(hold) - 1, 1] - slab.outputs(np.r_[slab.y0, slab.v])[-1]
        ),
    }, nonlinear[-1]


def settling(cells):
    config = LIMITS["settling"]
    slab = Slab(cells, CONTROL["bias_V"])
    reference = np.array(slab.response(config["frequency_Hz"]))
    runs, values = zip(*(trace(cells, n) for n in config["steps"]))
    coarse, fine = values
    y, state = 2 * fine - coarse
    return {
        "cells": cells,
        "frequency_Hz": config["frequency_Hz"],
        "runs": list(runs),
        "fine_Y_relative": abs(fine[0] / reference[0] - 1),
        "extrapolated_Y_relative": abs(y / reference[0] - 1),
        "extrapolated_phase_deg": phase(y, reference[0]),
        "extrapolated_state_relative": abs(state / reference[1] - 1),
        "coarse_to_fine_error_ratio": abs(
            (coarse[0] - reference[0]) / (fine[0] - reference[0])
        ),
    }


def continuous(cells):
    f, cycles = CONTINUOUS["frequency_Hz"], CONTINUOUS["cycles"]
    slab = Slab(cells, CONTROL["bias_V"])
    exact = slab.continuous(f, cycles)
    changes = abs(exact[:-1] / exact[1:] - 1)
    errors = []
    for steps in CONTINUOUS["time_steps_per_cycle"]:
        wave, _ = slab.transient(steps, f, cycles)
        errors.append(np.max(abs(harmonic(wave, steps) / exact - 1), axis=0))
    errors = np.array(errors)
    return {
        "cells": cells,
        "frequency_Hz": f,
        "Y_S_cm2": pair(exact[:, 0]),
        "centroid_um_per_V": pair(exact[:, 1]),
        "last_cycles_Y_relative": changes[:, 0].tolist(),
        "last_cycles_state_relative": changes[:, 1].tolist(),
        "maximum_grid_relative_errors_Y_centroid": errors.tolist(),
        "minimum_order": np.min(np.log2(errors[:-1] / errors[1:])),
        "stationary_final_relative": abs(exact[-1] / slab.response(f) - 1).tolist(),
    }


def failures(report):
    missed = []

    def require(case, value, upper, lower=0):
        values = np.asarray(value)
        if not (
            np.isfinite(values).all()
            and (values >= lower).all()
            and (values <= upper).all()
        ):
            missed.append(case)

    b, m, s = (LIMITS[k] for k in ("blocking", "mixed", "settling"))
    for section in ("blocking", "mixed"):
        grids = report[section]["grids"]
        if [r["cells"] for r in grids] != LIMITS[section]["cells"] or report[section][
            "frequency_Hz"
        ] != LIMITS[section]["frequency_Hz"]:
            missed.append(section + " grid")
        for row in grids:
            for k in ("oscillating_inventory_per_V", "terminal_mismatch_S_cm2"):
                require(f"{section} {row['cells']} {k}", row[k], ions.LIMITS[k])

    block = report["blocking"]
    fine = block["grids"][-1]
    for k in ("Y", "centroid"):
        require(
            "blocking fine " + k,
            fine["relative_" + k],
            b["max_fine_complex_" + k + "_relative"],
        )
        require(
            "blocking order " + k,
            block["minimum_order"]["relative_" + k],
            np.inf,
            b["min_order"],
        )
    require("blocking phase", fine["phase_deg"], b["max_fine_phase_deg"])
    mix = report["mixed"]
    for row in mix["grids"]:
        for k in ("relative_Y", "relative_centroid", "phase_deg"):
            require(f"mixed {row['cells']} {k}", row[k], m["max_" + k])
        require(
            f"mixed {row['cells']} stability",
            row["slowest_rate_per_s"],
            np.inf,
            m["min_relaxation_rate_per_s"],
        )
    require("mixed step ratio", mix["minimum_step_ratio"], np.inf, m["min_step_ratio"])
    for k in ("Y", "centroid"):
        require(
            "mixed mesh " + k,
            mix["last_step_relative_" + k],
            m["max_mesh_step_" + k + "_relative"],
        )

    lo, hi = periodic.CRITERIA["minimum"], periodic.CRITERIA["maximum"]
    if [row["cells"] for row in report["settling"]] != s["cells"]:
        missed.append("settling cells")
    for row in report["settling"]:
        name = f"settling {row['cells']} cells"
        if [run["steps"] for run in row["runs"]] != s["steps"] or row[
            "frequency_Hz"
        ] != s["frequency_Hz"]:
            missed.append(name + " protocol")
        for k in (
            "fine_Y_relative",
            "extrapolated_Y_relative",
            "extrapolated_phase_deg",
            "extrapolated_state_relative",
            "coarse_to_fine_error_ratio",
        ):
            require(name + " " + k, row[k], hi[k], lo.get(k, 0))
        for run in row["runs"]:
            case = f"{name} {run['steps']} steps"
            for k in (
                "inventory_relative",
                "face_spread_over_signal",
                "preconditioned_centroid_error_um",
            ):
                require(case + " " + k, run[k], hi[k])
            for k in ("Y", "centroid"):
                require(
                    case + " harmonic " + k,
                    run["harmonic_" + k + "_relative"],
                    s["max_relative_harmonic_" + k],
                )
            require(case + " phase", run["phase_deg"], s["max_phase_deg"])
            require(
                case + " decay",
                run["centroid_decay_error"],
                s["max_relative_centroid_decay_error"],
            )
            for k in ("last_cycles_Y_relative", "last_cycles_state_relative"):
                if len(run[k]) != s["cycles"] - 1:
                    missed.append(case + " cycle count")
                for index in (4, 6):
                    require(f"{case} cycle {index} {k}", run[k][index - 2], hi[k])
    if [row["cells"] for row in report["continuous"]] != CONTINUOUS["cells"]:
        missed.append("continuous cells")
    for row in report["continuous"]:
        case = f"continuous {row['cells']} cells"
        require(
            case + " temporal order",
            row["minimum_order"],
            np.inf,
            CONTINUOUS["min_temporal_order"],
        )
        require(
            case + " final grid",
            row["maximum_grid_relative_errors_Y_centroid"][-1],
            CONTINUOUS["max_relative_final_grid_all_harmonics"],
        )
        require(
            case + " stationary",
            row["stationary_final_relative"],
            CONTINUOUS["max_stationary_final_error"],
        )
        for k in ("last_cycles_Y_relative", "last_cycles_state_relative"):
            for index in (4, 6):
                require(f"{case} cycle {index} {k}", row[k][index - 2], hi[k])
    return missed


def evaluate():
    report = {
        "blocking": blocking(),
        "mixed": mixed(),
        "settling": [settling(cells) for cells in LIMITS["settling"]["cells"]],
        "continuous": [continuous(cells) for cells in CONTINUOUS["cells"]],
    }
    report["failures"] = failures(report)
    return report


if __name__ == "__main__":
    data = evaluate()
    print(json.dumps(data, indent=2, allow_nan=False))
    raise SystemExit(int(bool(data["failures"])))
