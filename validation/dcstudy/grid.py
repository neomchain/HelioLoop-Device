"""Grid-paired native controls. Reuse the original gates and keep every miss."""

import json
from dataclasses import replace
from hashlib import sha256

import numpy as np
from scipy.constants import c, h
from scipy.constants import elementary_charge as q

from helioloop_device import Device, Project, metrics, sweep

from ..audit import LIMITS, ac_errors, charge_error, check, limits_for, rms
from .reference import HERE, PLAN


def conservation(device, states):
    charge, spread, relative, continuity = [], [], [], []
    for state in states:
        n, p, jn, jp, r = device.fields(state.variables)
        if not np.all((n > 0) & (p > 0)) or not np.isfinite(n + p).all():
            raise ArithmeticError("Nonphysical carrier density")
        net = q * ((r - device.generation) @ device.width)
        total = jn + jp
        scale = max(1.0, max(abs(total)))
        continuity.append(
            max(abs(jn[-1] - jn[0] - net), abs(jp[-1] - jp[0] + net)) / scale
        )
        spread.append(np.ptp(total))
        relative.append(spread[-1] / scale)
        charge.append(charge_error(device, state))
    return {
        "max_current_spread_A_cm2": max(spread),
        "charge_imbalance_C_cm2": max(charge),
        "relative_current_spread_with_1A_floor": max(relative),
        "carrier_continuity_with_1A_floor": max(continuity),
    }


def short_circuit(d, state, profile):
    nodes, _ = d.profile(state)
    errors = {}
    for col, band in enumerate(("Ec", "Efn", "Efp", "Ev", "n", "p"), 1):
        ref = np.interp(nodes["x_um"], profile[:, 0], profile[:, col])
        if col < 5:
            errors[f"{band}_rms_eV"] = rms(nodes[band + "_eV"] - ref)
        else:
            errors[f"{band}_rms_log10"] = rms(np.log10(nodes[band + "_cm3"] / ref))
    for col, key in ((10, "generation"), (11, "recombination")):
        ref = np.interp(nodes["x_um"], profile[:, 0], profile[:, col])
        actual = nodes[key + "_cm3_s"]
        if d.incident:
            errors[key + "_relative_L1"] = (abs(actual - ref) @ d.width) / (
                abs(ref) @ d.width
            )
        else:
            np.testing.assert_array_equal(ref, 0)
            np.testing.assert_array_equal(actual, 0)
    if d.incident:
        ((wavelength, flux),) = d.project.spectrum
        transmitted = flux * np.exp(
            -sum(l.alpha * l.width_um * 1e-4 for l in d.project.layers)
        )
        balance = transmitted + d.generation @ d.width
        errors["photon_balance_relative"] = abs(balance / flux - 1)
        errors["energy_balance_relative"] = abs(
            balance * h * c / (wavelength * 1e-9) / d.incident - 1
        )
    return errors


def experiment(name, project, native, mirror):
    d = Device(project)
    iv = native["iv"].copy()
    if iv.shape != (40, 2) or iv[0, 0] != 0 or np.any(np.diff(iv[:, 0]) <= 0):
        raise ValueError("Incomplete voltage sweep")
    iv[:, 1] *= 1e-3
    curve, states = sweep(d, iv[:, 0])
    np.testing.assert_array_equal(curve[:, 0], iv[:, 0])
    delta = abs(curve[:, 1] - iv[:, 1])
    peak = max(abs(iv[:, 1]))
    errors = conservation(d, states)
    errors.update(short_circuit(d, states[0], native["profile"]))
    errors["max_current_over_peak"] = max(delta) / peak
    errors["rms_current_over_peak"] = rms(delta) / peak
    if d.incident:
        model, target = (metrics(data, d.incident) for data in (curve, iv))
        errors.update({key: abs(model[key] - target[key]) for key in target})
        errors["max_generating_current_A_cm2"] = max(delta[iv[:, 1] <= 0])
    responses = ac_errors(d, states[0], native, mirror)
    return {
        "cells_per_layer": project.cells_per_layer,
        "current_A_cm2": curve[:, 1].tolist(),
        "worst_voltage_V": iv[np.argmax(delta), 0],
        "errors": errors,
        "ac_eqe_errors": responses,
        **gates(name, errors, responses),
    }


def gates(name, errors, responses):
    values = {**errors, **responses}
    regression = check(values, limits_for("scaps", name))
    targets = check(values, LIMITS["scaps_targets"])
    stress = check(errors, LIMITS["stress"])
    return {
        "regression_failures": regression,
        "target_failures": targets,
        "stress_failures": stress,
        "dc_pass": not stress
        and not any(key not in responses for key in regression + targets),
    }


def digest(path):
    return sha256(
        path.read_bytes().replace(b"\r\n", b"\n")
        if path.suffix == ".json"
        else path.read_bytes()
    ).hexdigest()


def grid(name):
    folder = HERE.parent / "data" / name
    result = {
        "sha256_text_LF": {
            f: digest(folder / f)
            for f in ("project.json", "native.npz", "reflected.npz")
        }
    }
    p = Project.load(folder / "project.json")
    with (
        np.load(folder / "native.npz") as native,
        np.load(folder / "reflected.npz") as mirror,
    ):
        for mode in PLAN["conventions"]:
            runs = []
            for count in PLAN["cells_per_layer"]:
                project = replace(p, statistics_convention=mode, cells_per_layer=count)
                runs.append(experiment(name, project, native, mirror))
            result[mode] = runs
    return result


if __name__ == "__main__":
    report = {name: grid(name) for name in PLAN["cases"]}
    print(json.dumps(report, allow_nan=False, indent=2))
    raise SystemExit(
        int(
            any(
                not run["dc_pass"]
                or run["regression_failures"]
                or run["target_failures"]
                for case in report.values()
                for mode in PLAN["conventions"]
                for run in case[mode]
            )
        )
    )
