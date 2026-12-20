"""Infer contact electrochemical perturbations in archived dark equilibrium films."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.constants import elementary_charge as Q

from ..acprobe import probe

HERE = Path(__file__).resolve().parent
NATIVE = HERE.parent / "acprobe" / "native.json"
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))
VT = probe.VT


def contact_density(project, work):
    """Equilibrium n,p in cm^-3 for the two external surfaces, left then right."""
    if (
        project.statistics_convention != "legacy-25.9mV"
        or project.temperature != 300
        or project.reference_temperature not in (None, 300)
        or len(work) != 2
    ):
        raise ValueError("Only the archived 300 K thermal convention is supported")
    densities = []
    for layer, phi in zip((project.layers[0], project.layers[-1]), work):
        if (
            layer.profiles
            or layer.multivalent
            or any(t.density for t in layer.traps)
            or layer.doping_end is not None
        ):
            raise ValueError(
                "These surface neutrality equations require uniform, uncharged trap fixtures"
            )
        if phi is None:
            product = layer.nc * layer.nv * np.exp(-layer.eg / VT)
            net = layer.doping
            majority = (abs(net) + np.hypot(net, 2 * np.sqrt(product))) / 2
            minority = product / majority
            densities.append((majority, minority) if net >= 0 else (minority, majority))
        else:
            densities.append(
                (
                    layer.nc * np.exp((layer.chi - phi) / VT),
                    layer.nv * np.exp((phi - layer.chi - layer.eg) / VT),
                )
            )
    out = np.asarray(densities)
    if not np.isfinite(out).all() or np.any(out <= 0):
        raise ValueError("Nonpositive or nonfinite contact density")
    return out


def exchange_scale(project, work):
    """Printed mA/cm² per unit of thermal electrochemical drive."""
    speeds = np.asarray([project.left_contact, project.right_contact], float)
    if not np.isfinite(speeds).all() or np.any(speeds <= 0):
        raise ValueError("Positive finite surface exchange speeds required")
    return 1000 * Q * contact_density(project, work) * speeds


def invert(project, work, endpoints):
    """Return the complex electrode drive matrix [left, right] × [electron, hole]."""
    rows = np.asarray(endpoints, float)
    if rows.shape != (2, 16) or not np.all(np.isfinite(rows)):
        raise ValueError("Require two finite 16-column AC endpoints")
    quasi = rows[:, 12::2] + 1j * rows[:, 13::2]
    current = rows[:, 2:6:2] + 1j * rows[:, 3:6:2]
    return quasi + np.array([[-1.0], [1.0]]) * current / exchange_scale(project, work)


def tabulation_radius(project, work, endpoints):
    """Worst complex norm from F, individual J and fixed-phi tabulation.

    The inputs contain rounded components, not independent Gaussian noise.
    Use a component rectangle plus a bound on the multiplicative density term.
    """
    current = np.abs(endpoints[:, 2:6].reshape(2, 2, 2))
    place = np.floor(np.log10(np.where(current > 0, current, 1.0)))
    half = 0.5 * 10 ** (1 + place - LIMITS["current_significant_digits"])
    phi_bound = np.array(
        [0.0 if phi is None else LIMITS["work_function_half_unit_eV"] for phi in work]
    )[:, None, None]
    # Under either carrier law, |d(1/c)|/(1/c) <= exp(|dPhi|/VT)-1.
    correction = half + (current + half) * np.expm1(phi_bound / VT)
    components = (
        LIMITS["quasi_fermi_half_unit"]
        + correction / exchange_scale(project, work)[:, :, None]
    )
    return np.linalg.norm(components, axis=2)


def fixture_rows():
    archive = json.loads(NATIVE.read_text(encoding="utf8"))
    samples = archive["samples"]
    if archive["ac_endpoint_columns"] != [
        "index",
        "um",
        "Jn_re",
        "Jn_im",
        "Jp_re",
        "Jp_im",
        "Jd_re",
        "Jd_im",
        "J_re",
        "J_im",
        "psi_re",
        "psi_im",
        "Fn_re",
        "Fn_im",
        "Fp_re",
        "Fp_im",
    ]:
        raise ValueError("Unexpected native AC layout")
    jobs = list(probe.jobs())
    if set(samples) != {k for k, *_ in jobs}:
        raise ValueError("Probe list and archive differ")
    for name, p, work, polarity in jobs:
        raw = samples[name]
        if (
            tuple(raw["work_function_eV"]) != work
            or raw["bias_setting"] != polarity
            or p.spectrum
            or p.series
            or p.shunt_conductance
        ):
            raise ValueError(f"Unexpected settings for {name}")
        cf = np.asarray(raw["cf"])
        np.testing.assert_allclose(cf[:, 0], probe.GRID, rtol=1e-8, atol=0)
        endpoints = np.asarray(raw["ac_endpoints"], float)
        np.testing.assert_allclose(
            endpoints[:, 1], [0, sum(l.width_um for l in p.layers)], atol=1e-8, rtol=0
        )
        # Use the rounded values supplied by the deck for fixed contacts.
        supplied = tuple(None if x is None else float(f"{x:.12f}") for x in work)
        yield name, p, supplied, endpoints, 1 / (cf[:, 3] + 1j * cf[:, 4])


def assess(drive, radius, expected, complete):
    error = np.abs(drive - expected)
    lower = float(np.maximum(error - radius, 0.0).max())
    upper = float((error + radius).max())
    limit = LIMITS["complex_drive_max_absolute"]
    outcome = "unresolved"
    if complete:
        if upper <= limit:
            outcome = "compatible"
        elif lower > limit:
            outcome = "incompatible"
    return {"lower": lower, "upper": upper, "classification": outcome}


def measure(p, work, rows, y):
    drive = invert(p, work, rows)
    radius = tabulation_radius(p, work, rows)
    complete = bool(np.all(rows[:, 2:6] != 0))
    psi = rows[:, 10] + 1j * rows[:, 11]
    max_psi_error = float(max(abs(psi - np.array([0.0, -1.0]))))
    reported = (rows[:, 8] + 1j * rows[:, 9]) * 1.0e-3 / VT
    parts = (rows[:, 2:8:2] + 1j * rows[:, 3:8:2]) * 1.0e-3 / VT
    total_error = abs(reported / y - 1)
    # Bound error in the independently printed totals themselves. Do not
    # reconstruct tiny residuals by subtracting large, rounded components.
    digits = LIMITS["current_significant_digits"]
    if np.all(rows[:, 8:10] != 0):
        place = np.floor(np.log10(abs(rows[:, 8:10])))
        half = 0.5 * 10 ** (place + 1 - digits) * 1.0e-3 / VT
        delta = abs(reported[0] - reported[1])
        rounding = np.linalg.norm(half, axis=1).sum()
        minimum = float(max(0.0, delta - rounding))
    else:
        minimum = None
    reliable = bool(
        complete
        and max_psi_error <= LIMITS["potential_drive_max_absolute"]
        and total_error.max() <= LIMITS["terminal_relative_to_signed_Y"]
    )
    tests = {
        name: assess(drive, radius, target, complete)
        for name, target in LIMITS["hypotheses"].items()
    }
    for test in tests.values():
        test["supported_at_both_terminals"] = (
            reliable and test["classification"] == "compatible"
        )
    return {
        "contact_density_cm3": contact_density(p, work).tolist(),
        "real": drive.real.tolist(),
        "imag": drive.imag.tolist(),
        "rounding_complete": complete,
        "tabulation_radius": radius.tolist(),
        "psi_error": max_psi_error,
        "endpoint_Y_error_relative": total_error.tolist(),
        "endpoint_imbalance_S_cm2": float(abs(reported[0] - reported[1])),
        "imbalance_lower_bound_S_cm2": minimum,
        "carrier_plus_displacement_sum_error_S_cm2": abs(
            parts.sum(axis=1) - reported
        ).tolist(),
        "sum_magnitudes_over_total": (abs(parts).sum(axis=1) / abs(reported)).tolist(),
        "terminal_consistency": reliable,
        "hypotheses": tests,
    }


def evaluate():
    fixtures = list(fixture_rows())
    results = {
        name: measure(p, work, rows, y[-1]) for name, p, work, rows, y in fixtures
    }
    signals = {k: y[-1] for k, _, _, _, y in fixtures}
    mirrors = {}
    for k, y in signals.items():
        if k + "mirror" in signals:
            other = signals[k + "mirror"]
            error = float(abs(y - other) / max(abs(y), abs(other)))
            mirrors[k] = {
                "relative": error,
                "passed": error <= LIMITS["complex_mirror_Y_relative"],
            }
    return {
        "archive_sha256_LF": sha256(
            NATIVE.read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest(),
        "frequency_Hz": float(probe.GRID[-1]),
        "cases": results,
        "mirrors": mirrors,
        "supported": {
            key: [
                name
                for name, r in results.items()
                if r["hypotheses"][key]["supported_at_both_terminals"]
            ]
            for key in LIMITS["hypotheses"]
        },
    }


if __name__ == "__main__":
    result = evaluate()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(
        int(
            len(result["supported"]["physical"]) != len(result["cases"])
            or not all(t["passed"] for t in result["mirrors"].values())
        )
    )
