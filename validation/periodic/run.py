"""Cross-check stationary AC against periodic, nonlinear backward Euler runs."""

import argparse
import json
from pathlib import Path

import numpy as np

from helioloop_device import (
    Device,
    IonicResponse,
    Layer,
    LinearResponse,
    Project,
    simulate_transient,
)
from helioloop_device.transient import Ion

CRITERIA = json.loads(Path(__file__).with_name("criteria.json").read_text())
PROTOCOL = CRITERIA["protocol"]
BIAS = PROTOCOL["bias_V"]
ION = Ion(0, 1, 1e14, 1e-9)


def fixture(mixed):
    # Use finite carrier exchange in the electronic case. Perfectly ohmic
    # contacts on a uniform slab could pass even with no carrier storage.
    layer = Layer(
        "film",
        1.0,
        0.0,
        eg=1.16 if mixed else 0.54,
        eps=12.0,
        nc=1e18,
        nv=1e18,
        mu_n=0.1 if mixed else 2.0,
        mu_p=0.04 if mixed else 2.0,
        traps=(),
    )
    contact = (None, None) if mixed else (500.0, 500.0)
    return Project(
        "periodic",
        (layer,),
        cells_per_layer=6,
        spectrum=(),
        left_contact=contact,
        right_contact=contact,
    )


def target(project, frequency, mixed):
    if mixed:
        response = IonicResponse(project, [ION], bias=BIAS)
        y, dc, _ = response.response(frequency)
        # Equal volumes, motion confined to the six interior cells.
        moment = response.device.x[1:-1] * 1e4 / len(dc)
        return y, moment @ dc, moment @ response.concentration
    device = Device(project)
    ac = LinearResponse(device, device.solve(BIAS, 0.0)).terminals(frequency)
    return ac.admittance, np.r_[ac.electron_log_density, ac.hole_log_density], None


def harmonics(samples, steps, count):
    """Peak complex coefficients of complete cycles ending at the last sample."""
    # Index 0 is excluded. Backward Euler outputs are defined at steps 1..N.
    values = np.asarray(samples)[-count * steps :]
    cycles = values.reshape(count, steps, -1)
    kernel = 2.0 / steps * np.exp(-2j * np.pi * np.arange(1, steps + 1) / steps)
    return kernel @ (cycles - cycles.mean(axis=1, keepdims=True))


def measure(project, frequency, mixed, steps, amplitude, cycles, reverse=False):
    time = np.array([0.0])
    if mixed:
        time = np.arange(PROTOCOL["hold_steps"] + 1) * PROTOCOL["hold_step_s"]
    voltage = np.full(len(time), -BIAS if reverse else BIAS)
    if reverse:
        time = np.r_[time, time[-1] + PROTOCOL["switch_s"]]
        voltage = np.r_[voltage, BIAS]
    k = np.arange(1, steps * cycles + 1)
    profiles = None if mixed else []
    result = simulate_transient(
        project,
        np.r_[time, time[-1] + k / (steps * frequency)],
        np.r_[voltage, BIAS + amplitude * np.sin(2 * np.pi * k / steps)],
        0.0,
        [ION] if mixed else [],
        electronic=True,
        snapshots=profiles,
    )
    drive = harmonics(result["terminal_V"], steps, cycles)[:, 0]
    current = harmonics(result["J_A_cm2"], steps, cycles)[:, 0]
    spread = np.max(result["current_spread_A_cm2"]) / abs(current[-1])
    if mixed:
        state = result["ion_1_centroid_um"]
        initial = state[len(time) - 1]
        inventory = np.max(abs(result["ion_1_cm2"] / (ION.density_cm3 * 1e-4) - 1))
    else:
        state = np.log([np.r_[p["n_cm3"], p["p_cm3"]] for p in profiles])
        initial, inventory = None, 0.0
    return {
        "y": current / drive,
        "state": harmonics(state, steps, cycles) / drive[:, None],
        "spread": spread,
        "initial": initial,
        "inventory": inventory,
    }


def relative(x, reference):
    return np.linalg.norm(x - reference) / np.linalg.norm(reference)


def check_case(mixed, frequency, cycles=PROTOCOL["cycles"]):
    project = fixture(mixed)
    ref, state, centroid = target(project, frequency, mixed)
    n, m = PROTOCOL["coarse_steps"], PROTOCOL["fine_steps"]
    amplitude = PROTOCOL["amplitude_V"]
    coarse = measure(project, frequency, mixed, n, amplitude, cycles)
    fine = measure(project, frequency, mixed, m, amplitude, cycles)
    small = measure(
        project, frequency, mixed, n, PROTOCOL["smaller_amplitude_V"], cycles
    )
    runs = [coarse, fine, small]
    y = 2 * fine["y"][-1] - coarse["y"][-1]
    x = 2 * fine["state"][-1] - coarse["state"][-1]
    errors = {
        "fine_Y_relative": relative(fine["y"][-1], ref),
        "extrapolated_Y_relative": relative(y, ref),
        "extrapolated_phase_deg": abs(np.angle(y / ref, deg=True)),
        "extrapolated_state_relative": relative(x, state),
        "coarse_to_fine_error_ratio": abs(
            (coarse["y"][-1] - ref) / (fine["y"][-1] - ref)
        ),
    }
    if mixed:
        errors["preconditioned_centroid_error_um"] = max(
            abs(run["initial"] - centroid) for run in runs
        )
        if frequency == PROTOCOL["mixed_Hz"][0]:
            reverse = measure(
                project, frequency, mixed, n, amplitude, cycles, reverse=True
            )
            runs.append(reverse)
            errors.update(
                history_initial_centroid_difference_um=abs(
                    reverse["initial"] - coarse["initial"]
                ),
                history_first_Y_relative=relative(reverse["y"][0], coarse["y"][0]),
                history_final_Y_relative=relative(reverse["y"][-1], coarse["y"][-1]),
            )
    for key, label in [("y", "Y"), ("state", "state")]:
        errors[f"amplitude_{label}_relative"] = relative(
            small[key][-1], coarse[key][-1]
        )
        errors[f"last_cycles_{label}_relative"] = max(
            relative(r[key][-2], r[key][-1]) for r in runs
        )
    errors["face_spread_over_signal"] = max(run["spread"] for run in runs)
    if mixed:
        errors["inventory_relative"] = max(run["inventory"] for run in runs)
    return {
        "case": "mixed" if mixed else "electronic",
        "frequency_Hz": frequency,
        "Y_S_cm2": {
            name: [z.real, z.imag]
            for name, z in [
                ("AC", ref),
                ("coarse", coarse["y"][-1]),
                ("fine", fine["y"][-1]),
                ("extrapolated", y),
                ("half_amplitude_coarse", small["y"][-1]),
            ]
        },
        "errors": errors,
    }


def failures(report):
    low, high = CRITERIA["minimum"], CRITERIA["maximum"]
    contrast = "mixed_capacitance_contrast_relative"
    keys = (set(low) | set(high)) - {contrast}
    history = {k for k in keys if k.startswith("history_")}
    ions = {"inventory_relative", "preconditioned_centroid_error_um"}
    failed = []

    def check(case, metrics, expected):
        for key in sorted(expected | set(metrics)):
            value = metrics.get(key, np.nan)
            if (
                key not in expected
                or not np.isfinite(value)
                or not low.get(key, 0) <= value <= high.get(key, np.inf)
            ):
                failed.append(f"{case}: {key}")

    extended = report.get("cycles") == 6
    expected_cases = (
        [("mixed", 0.32)]
        if extended
        else [
            (name, f)
            for name in ("mixed", "electronic")
            for f in PROTOCOL[name + "_Hz"]
        ]
    )
    if [
        (row["case"], row["frequency_Hz"]) for row in report["cases"]
    ] != expected_cases:
        failed.append("case list")
    if not extended:
        check("dispersion", report.get("dispersion", {}), {contrast})
    for row in report["cases"]:
        name, freq = row["case"], row["frequency_Hz"]
        expected = keys - history - ions
        if name == "mixed":
            expected |= ions
            if freq == PROTOCOL["mixed_Hz"][0]:
                expected |= history
        check(f"{name} {freq} Hz", row["errors"], expected)
    return failed


def run(extended=False):
    if extended:
        # Follow-up after the predeclared four-cycle settling failure.
        report = {"cycles": 6, "cases": [check_case(True, 0.32, cycles=6)]}
        report["failures"] = failures(report)
        return report
    cases = [check_case(True, f) for f in PROTOCOL["mixed_Hz"]]
    c = [
        row["Y_S_cm2"]["extrapolated"][1] / (2 * np.pi * row["frequency_Hz"])
        for row in cases
    ]
    cases.extend(check_case(False, f) for f in PROTOCOL["electronic_Hz"])
    report = {
        "cases": cases,
        "dispersion": {"mixed_capacitance_contrast_relative": (c[0] - c[1]) / c[0]},
    }
    report["failures"] = failures(report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--extended", action="store_true", help="repeat 0.32 Hz for six cycles"
    )
    data = run(parser.parse_args().extended)
    print(json.dumps(data, indent=2, allow_nan=False))
    raise SystemExit(int(bool(data["failures"])))
