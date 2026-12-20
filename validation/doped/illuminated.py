"""Test contact excitation on co-located DC and AC terminal exports."""

import json
from dataclasses import replace
from hashlib import sha256

import numpy as np
from scipy.constants import elementary_charge as Q

from .check import HERE, contact_density
from .probe import jobs

ARCHIVE = HERE / "light_native.json"
LIMITS = json.loads((HERE / "illuminated_criteria.json").read_text(encoding="utf8"))
VT = LIMITS["thermal_voltage_V"]


def inputs(density, equilibrium, speeds, rows):
    values = [np.asarray(v, dtype=float) for v in (density, equilibrium, speeds, rows)]
    for a, shape in zip(values, [(2, 2)] * 3 + [(2, 16)]):
        if a.shape != shape or not np.isfinite(a).all():
            raise ValueError(
                "Need finite two-terminal densities, velocities and AC rows"
            )
    if any(np.any(v <= 0) for v in values[:3]):
        raise ValueError("A positive population and exchange velocity are required")
    return values


def infer(density, equilibrium, speeds, rows):
    """Infer dimensionless reservoir drives with Boltzmann populations.

    For each species the density derivative has opposite sign to the other
    species, as does its charge. Both products therefore have the same sign.
    The target population responds at the equilibrium contact density.
    """
    c, ceq, s, r = inputs(density, equilibrium, speeds, rows)
    psi = r[:, 10:11] + 1j * r[:, 11:12]
    f = r[:, 12::2] + 1j * r[:, 13::2]
    j = r[:, 2:6:2] + 1j * r[:, 3:6:2]
    return c / ceq * (psi + f) - psi + np.array([[-1], [1]]) * j / (1000 * Q * s * ceq)


def half_place(a, digits):
    """Scientific notation with the specified count of significant digits."""
    # A printed zero with no known exponent is excluded from decisions below.
    x = np.where(a == 0, 1.0, np.abs(a))
    return 0.5 * 10.0 ** (np.floor(np.log10(x)) + 1 - digits)


def uncertainty(density, equilibrium, speeds, rows):
    """Upper bound on |delta drive| from rectangular printed-decimal cells."""
    c, ceq, s, r = inputs(density, equilibrium, speeds, rows)
    ratio = (c / ceq)[:, :, None]
    dr = (half_place(c, 9) / ceq)[:, :, None]
    j = r[:, 2:6].reshape(2, 2, 2)
    f = r[:, 12:16].reshape(2, 2, 2)
    psi = r[:, None, 10:12]
    dpsi = df = 5e-7
    corners = ratio * df + abs(ratio - 1) * dpsi + dr * (abs(psi + f) + df + dpsi)
    corners += half_place(j, 7) / (1000 * Q * s * ceq)[:, :, None]
    return np.linalg.norm(corners, axis=2), np.all(j != 0, axis=2)


def classify(error, radius, complete):
    limit = LIMITS["drive_error_max_absolute"]
    low = np.maximum(error - radius, 0)
    high = error + radius
    labels = np.where(
        complete & (high <= limit),
        "compatible",
        np.where(complete & (low > limit), "incompatible", "unresolved"),
    )
    outcome = "unresolved"
    if np.all(labels == "compatible"):
        outcome = "compatible"
    elif np.any(labels == "incompatible"):
        outcome = "incompatible"
    return {
        "lower": low.tolist(),
        "upper": high.tolist(),
        "channels": labels.tolist(),
        "overall": outcome,
    }


def check_point(name, job, sample):
    label, p, _temp, mirror, bias = job
    if (sample["case"], sample["mirror"], sample["bias_setting"]) != (
        name,
        mirror,
        bias,
    ):
        raise ValueError(f"Inconsistent orientation for {label}")
    p = replace(p, statistics_convention="legacy-25.9mV")
    if mirror:
        p = replace(
            p,
            layers=p.layers[::-1],
            left_contact=p.right_contact,
            right_contact=p.left_contact,
        )
    dc = np.asarray(sample["dc_endpoints"])
    rows = np.asarray(sample["ac_endpoints"])
    cf = np.asarray(sample["cf"])
    if (
        dc.shape != (2, 9)
        or cf.shape != (5, 5)
        or not np.isfinite(dc).all()
        or not np.isfinite(cf).all()
    ):
        raise ValueError("Incomplete DC or admittance archive")
    np.testing.assert_array_equal(dc[:, :2], rows[:, :2])
    np.testing.assert_allclose(dc[:, 0], [0, sample["nodes"] - 1], atol=0, rtol=0)
    np.testing.assert_allclose(
        dc[:, 1], [0, sum(layer.width_um for layer in p.layers)], rtol=0, atol=5e-7
    )
    np.testing.assert_array_equal(dc[:, 8], [p.layers[0].doping, p.layers[-1].doping])
    alpha = p.layers[0].alpha
    flux = p.spectrum[0][1] if p.spectrum else 0
    generation = alpha * flux * np.exp(-alpha * dc[:, 1] * 1e-4)
    np.testing.assert_allclose(
        dc[:, 7], generation[::-1] if mirror else generation, rtol=1e-8, atol=0
    )
    source = "reflected.npz" if mirror else "native.npz"
    with np.load(HERE.parent / "data" / name / source) as f:
        reference = f["cf"][:5]
    np.testing.assert_array_equal(cf[:, 0], reference[:, 0])
    errors = np.max(abs(cf[:, 1:3] - reference[:, 1:3]), axis=0)
    replicated = bool(
        errors[0] <= LIMITS["native_C_absolute_nF_cm2"]
        and errors[1] <= LIMITS["native_G_absolute_S_cm2"]
    )
    ceq = contact_density(p, (None, None))
    speeds = np.array([p.left_contact, p.right_contact])
    c = dc[:, 2:4]
    drive = infer(c, ceq, speeds, rows)
    radius, complete = uncertainty(c, ceq, speeds, rows)
    y = 1 / complex(*cf[-1, 3:5])
    normalized = (rows[:, 8] + 1j * rows[:, 9]) * 1e-3 / VT
    error = abs(normalized / y - 1)
    psi_error = float(np.max(abs(rows[:, 10] + 1j * rows[:, 11] - np.array([0, -1]))))
    consistent = bool(
        error.max() <= LIMITS["terminal_relative_to_signed_Y"]
        and psi_error <= LIMITS["psi_max_absolute"]
    )
    tests = {}
    for key, target in LIMITS["hypotheses"].items():
        result = classify(abs(drive - target), radius, complete)
        result["supported"] = (
            replicated and consistent and result["overall"] == "compatible"
        )
        tests[key] = result
    return {
        "max_abs_C_nF_cm2_G_S_cm2_vs_frozen": errors.tolist(),
        "replicated": replicated,
        "density_ratio": (c / ceq).tolist(),
        "real": drive.real.tolist(),
        "imag": drive.imag.tolist(),
        "tabulation_radius": radius.tolist(),
        "rounding_complete": complete.tolist(),
        "psi_error": psi_error,
        "endpoint_Y_relative": error.tolist(),
        "signed_Y_S_cm2": [y.real, y.imag],
        "from_Z_minus_printed_C_nF_cm2": float(
            y.imag * 1e9 / (2 * np.pi * cf[-1, 0]) - cf[-1, 1]
        ),
        "from_Z_minus_printed_G_S_cm2": float(y.real - cf[-1, 2]),
        "terminal_consistency": consistent,
        "hypotheses": tests,
    }


def evaluate():
    raw = ARCHIVE.read_bytes().replace(b"\r\n", b"\n")
    native = json.loads(raw)
    if (native["temperature_K"], native["bias_V"], native["frequency_Hz"]) != (
        300,
        0,
        100000,
    ):
        raise ValueError("Wrong native operating point")
    samples = native["samples"]
    if set(samples) != {job[0] for _, job in jobs()}:
        raise ValueError("Incomplete fixture set")
    cases = {job[0]: check_point(name, job, samples[job[0]]) for name, job in jobs()}
    mirrors = {}
    for name, job in jobs():
        if not job[3]:
            y, z = [
                complex(*cases[job[0][:-1] + i]["signed_Y_S_cm2"]) for i in ("0", "1")
            ]
            delta = abs(y - z) / max(abs(y), abs(z))
            mirrors[name] = {
                "relative": delta,
                "passed": delta <= LIMITS["mirror_Y_relative"],
            }
    return {
        "archive_sha256_LF": sha256(raw).hexdigest(),
        "cases": cases,
        "mirrors": mirrors,
        "physical_acceptance": all(
            c["hypotheses"]["physical"]["supported"] for c in cases.values()
        )
        and all(r["passed"] for r in mirrors.values()),
    }


if __name__ == "__main__":
    report = evaluate()
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(0 if report["physical_acceptance"] else 1)
