"""Read-only comparisons. Use python -m validation.audit --output audit.json."""

import argparse
import hashlib
import json
import platform
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
import scipy
from scipy.constants import c, h
from scipy.constants import elementary_charge as Q

from helioloop_device import Device, LinearResponse, Project, Trap, metrics, sweep

from .sesame_tutorial import project as sesame_project

HERE = Path(__file__).resolve().parent
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))
CASES = ("silicon", "silicon-dark", "silicon-half-flux", "cdte", "cigs", "perovskite")


def check(values, limits):
    """Errors must be nonnegative, finite and bounded. Missing values fail closed."""
    return [
        key
        for key, bound in limits.items()
        if key not in values or not 0 <= values[key] <= bound
    ]


def rms(array):
    return float(np.sqrt(np.mean(np.square(array))))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def charge_error(d, state):
    n, p, *_ = d.fields(state.variables)
    rho = d.doping + p - n
    if d.charged:
        rho = rho + d.trap_charge(n, p)[0]
    flux = d.flux_factor * np.diff(state.variables[::3])
    return abs(flux[-1] - flux[0] + Q * (rho @ d.width))


def ac_errors(d, short, raw, mirror):
    out = {}
    cf, cv = raw["cf"], raw["cv"]
    response = LinearResponse(d, short)
    _, states = sweep(d, cv[:, 0])
    for axis, grid, freq, response_values in (
        ("f", cf, cf[:, 0], [response.admittance(f) for f in cf[:, 0]]),
        ("v", cv, 1e5, [LinearResponse(d, s).admittance(1e5) for s in states]),
    ):
        y = np.array(response_values)
        cap = y.imag * 1e9 / (2 * np.pi * freq)
        for label, ref in (("native", grid), ("reflected", mirror["c" + axis])):
            np.testing.assert_array_equal(grid[:, 0], ref[:, 0])
            out[f"{label}_C{axis}_nF_cm2"] = np.max(abs(cap - ref[:, 1]))
            out[f"{label}_G{axis}_S_cm2"] = np.max(abs(y.real - ref[:, 2]))
    qe = mirror["qe"]
    dark = LinearResponse(d, d.equilibrium()).eqe(qe[:, 0])
    out["EQE_max_abs_fraction"] = np.max(abs(dark - qe[:, 1] / 100))
    return out


def scaps(name, statistics="si", cells=None):
    folder = HERE / "data" / name
    p = Project.load(folder / "project.json")
    d = Device(
        replace(
            p,
            statistics_convention=statistics,
            cells_per_layer=p.cells_per_layer if cells is None else cells,
        )
    )
    with (
        np.load(folder / "native.npz") as raw,
        np.load(folder / "reflected.npz") as mirror,
    ):
        iv, profiles = raw["iv"], raw["profile"]
        if (
            iv.shape != (40, 2)
            or mirror["qe"].shape != (19, 2)
            or any(
                archive[key].shape != (7, 3)
                for archive in (raw, mirror)
                for key in ("cv", "cf")
            )
        ):
            raise ValueError("Incomplete benchmark data")
        native = np.c_[iv[:, 0], iv[:, 1] * 1e-3]
        curve, states = sweep(d, native[:, 0])
        np.testing.assert_array_equal(curve[:, 0], native[:, 0])
        errors = ac_errors(d, states[0], raw, mirror)
    delta = abs(curve[:, 1] - native[:, 1])
    peak = max(abs(native[:, 1]))
    errors.update(
        rms_current_over_peak=rms(delta) / peak,
        max_current_over_peak=max(delta) / peak,
        max_current_spread_A_cm2=max(np.ptp(d.currents(s)) for s in states),
        charge_imbalance_C_cm2=max(charge_error(d, s) for s in states),
    )
    details = {
        "input_sha256": {
            key: digest(folder / key) for key in ("native.npz", "reflected.npz")
        },
        "JV_rms_A_cm2": rms(delta),
        "JV_max_abs_A_cm2": max(delta),
        "JV_worst_voltage_V": native[np.argmax(delta), 0],
    }
    if d.incident:
        py, ref = (metrics(data, d.incident) for data in (curve, native))
        details.update(python=py, reference=ref)
        errors.update({key: abs(py[key] - ref[key]) for key in ref})
        errors["max_generating_current_A_cm2"] = max(delta[native[:, 1] <= 0])
        # All archived light cases are monochromatic flat stacks with no reflection.
        ((wl, flux),) = d.project.spectrum
        transmitted = flux * np.exp(
            -sum(l.width_um * 1e-4 * l.alpha for l in d.project.layers)
        )
        accounted = transmitted + d.generation @ d.width
        errors["photon_balance_relative"] = abs(accounted / flux - 1)
        errors["energy_balance_relative"] = abs(
            accounted * h * c / (wl * 1e-9) / d.incident - 1
        )
    nodes = d.profile(states[0])[0]
    for i, band in enumerate(("Ec", "Efn", "Efp", "Ev", "n", "p"), 1):
        ref = np.interp(nodes["x_um"], profiles[:, 0], profiles[:, i])
        if i < 5:
            errors[band + "_rms_eV"] = rms(nodes[band + "_eV"] - ref)
        else:
            errors[band + "_rms_log10"] = rms(np.log10(nodes[band + "_cm3"] / ref))
    for i, key in enumerate(("generation", "recombination"), 10):
        ref = np.interp(nodes["x_um"], profiles[:, 0], profiles[:, i])
        val = nodes[key + "_cm3_s"]
        if d.incident:
            errors[key + "_relative_L1"] = (abs(ref - val) @ d.width) / (
                abs(ref) @ d.width
            )
        else:
            np.testing.assert_array_equal(ref, 0)
            np.testing.assert_array_equal(val, 0)
    return errors, details


def sesame():
    reference = np.loadtxt(
        HERE / "sesame_tutorial_reference.csv", delimiter=",", skiprows=1
    )
    if reference.shape != (21, 2):
        raise ValueError("Incomplete Sesame curve")
    reference[:, 1] *= -1
    curve, _ = sweep(Device(sesame_project()), reference[:, 0])
    py, ref = (metrics(data, 0) for data in (curve, reference))
    errors = {key: abs(py[key] - ref[key]) for key in ref if ref[key] is not None}
    errors["rms_current_A_cm2"] = rms(curve[:, 1] - reference[:, 1])
    return errors, {"python": py, "reference": ref}


def mesh():
    p = Project.load(HERE / "data/silicon/project.json")
    v = (0.0, 0.4, 0.78)
    j = {}
    for cells in (20, 40, 80, 160):
        curve, _ = sweep(Device(replace(p, cells_per_layer=cells)), v)
        j[cells] = curve[:, 1].tolist()
    diff = abs(np.subtract(j[160], j[80]))
    return {
        "Jsc_change_A_cm2": diff[0],
        "J04_change_A_cm2": diff[1],
        "J078_relative_change": diff[2] / abs(j[160][2]),
    }, {"voltages_V": v, "current_by_cells_per_layer_A_cm2": j}


def stress_cases():
    p = Project.load(HERE / "data/silicon/project.json")
    a, b = p.layers
    yield "reverse", p, -1.0
    yield "cold", replace(p, temperature=250.0), 0.3
    yield "hot", replace(p, temperature=370.0), 0.3
    yield "high_injection", p, 0.78
    trap = Trap(1e-10, 1e-10, 0.0, 1e18, "donor")
    yield "dense_traps", replace(p, layers=(a, replace(b, traps=(trap,)))), 0.1
    yield "offset_0.5eV", replace(p, layers=(a, replace(b, chi=b.chi + 0.5))), 0.1


def stress(project, voltage):
    d = Device(project)
    state = d.solve(voltage)
    currents = d.currents(state)
    n, p, jn, jp, rec = d.fields(state.variables)
    if not np.all((n > 0) & (p > 0)):
        raise ValueError("Nonpositive carrier distribution")
    net = Q * ((rec - d.generation) @ d.width)
    scale = max(1.0, max(abs(currents)))
    return {
        "charge_imbalance_C_cm2": charge_error(d, state),
        "relative_current_spread_with_1A_floor": np.ptp(currents) / scale,
        "carrier_continuity_with_1A_floor": max(
            abs(jn[-1] - jn[0] - net), abs(jp[-1] - jp[0] + net)
        )
        / scale,
    }, {
        "voltage_V": voltage,
        "current_A_cm2": d.terminal(state)[1],
        "iterations": state.iterations,
    }


def limits_for(group, name):
    bounds = LIMITS[group].copy()
    if name == "silicon-dark":
        for key in (
            "Jsc_A_cm2",
            "Voc_V",
            "Vmp_V",
            "Jmp_delivered_A_cm2",
            "Pmp_W_cm2",
            "FF",
            "PCE_percent",
            "max_generating_current_A_cm2",
            "generation_relative_L1",
            "recombination_relative_L1",
            "photon_balance_relative",
            "energy_balance_relative",
        ):
            del bounds[key]
    return bounds


def jobs(statistics="si"):
    for name in CASES:
        yield "scaps", name, scaps, (name, statistics)
    yield "sesame", "cds-cdte", sesame, ()
    yield "mesh", "mesh", mesh, ()
    for name, p, v in stress_cases():
        yield "stress", name, stress, (p, v)


def run(statistics="si"):
    report = {
        "scaps_statistics": statistics,
        "host": f"{platform.system()} {platform.machine()}",
        "versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "limits": LIMITS,
        "cases": {},
        "gate_failures": [],
        "target_failures": [],
    }
    for group, name, function, args in jobs(statistics):
        start = time.perf_counter()
        targets = LIMITS["scaps_targets"] if group == "scaps" else {}
        try:
            errors, details = function(*args)
            failed = check(errors, limits_for(group, name))
            missed = check(errors, targets)
            row = {
                "errors": errors,
                "details": details,
                "gate_failures": failed,
                "target_failures": missed,
            }
        except Exception as exc:
            # Continue collecting independent cases and keep the failed case visible.
            failed, missed = ["execution"], list(targets)
            row = {
                "exception": f"{type(exc).__name__}: {exc}",
                "gate_failures": failed,
                "target_failures": missed,
            }
        row["elapsed_s"] = round(time.perf_counter() - start, 4)
        report["cases"][name] = row
        if failed:
            report["gate_failures"].append(name)
        if missed:
            report["target_failures"].append(name)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--statistics", choices=("si", "legacy-25.9mV"), default="si")
    parser.add_argument(
        "--strict", action="store_true", help="Require the additional parity targets"
    )
    args = parser.parse_args()
    result = run(args.statistics)
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(text, encoding="utf8")
        print("Regression failures", result["gate_failures"])
        print("Missed scientific targets", result["target_failures"])
    else:
        print(text)
    raise SystemExit(
        int(
            bool(result["gate_failures"] or (args.strict and result["target_failures"]))
        )
    )
