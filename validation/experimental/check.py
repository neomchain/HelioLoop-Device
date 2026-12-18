"""Replay one-sun measurements. No fitting against held-out maps or threshold changes."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from helioloop_device.analysis import metrics
from helioloop_device.engine import Q
from helioloop_device.optics import standard_spectrum
from helioloop_device.tandem import series_curve, shared_contact

HERE = Path(__file__).resolve().parent
SUN = 0.1  # W/cm²
WB = "WB417n8_Cpapy_CZ"
MS = "MS874n4papy_C_CZ"


def verify_sources():
    hashes = json.loads((HERE / "sha256.json").read_text())
    for name, digest in hashes.items():
        if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source checksum mismatch for {name}")
    return len(hashes)


def _maps(device, response):
    """CZ data. Row labels set source A, column labels source B."""
    a, b = (
        np.genfromtxt(
            HERE / "pvcircuit" / f"{device}_{response}{port}.csv", delimiter=","
        )
        for port in "AB"
    )
    if not (np.array_equal(a[1:, 0], b[1:, 0]) and np.array_equal(a[0, 1:], b[0, 1:])):
        raise ValueError("Inconsistent sweep axes")
    x, y = np.meshgrid(a[1:, 0], a[0, 1:], indexing="ij")
    return x, y, a[1:, 1:], b[1:, 1:]


def _pool(v, j):
    """Pool neighboring current reversals, collapsing each block to its centroid."""
    blocks = []
    for voltage, current in sorted(zip(v, j)):
        blocks.append((voltage, current, 1))
        while len(blocks) > 1 and blocks[-2][1] >= blocks[-1][1]:
            x, y, n = blocks.pop()
            a, b, m = blocks.pop()
            blocks.append(((x * n + a * m) / (n + m), (y * n + b * m) / (n + m), n + m))
    return np.array(blocks)[:, :2]


def _branches(device, resistance, sign_a):
    """Single-output sweeps at zero partner voltage, de-embed shared resistance."""
    va, vb, ja, jb = _maps(device, "J")
    ja, jb = ja / 1000, jb / 1000
    drop = resistance * (ja + jb)
    valid = np.isfinite(drop)
    a = valid & np.isclose(vb, 0)
    b = valid & np.isclose(va, 0)
    bottom = _pool(sign_a * (va[a] - drop[a]), sign_a * ja[a])
    top = _pool(drop[b] - vb[b], -jb[b])
    counts = {
        "top_samples": int(b.sum()),
        "top_knots": len(top),
        "bottom_samples": int(a.sum()),
        "bottom_knots": len(bottom),
    }
    return top, bottom, counts


def _rmse(delta):
    if not delta.size or not np.isfinite(delta).all():
        raise ValueError("Invalid comparison domain")
    return float(np.sqrt(np.mean(delta**2)))


def _predict(curve, current):
    return np.interp(current, curve[:, 1], curve[:, 0], left=np.nan, right=np.nan)


def _one_sun(curve):
    m = metrics(curve, SUN)
    return {
        "Voc_V": m["Voc_V"],
        "Jsc_mA_cm2": 1000 * m["Jsc_A_cm2"],
        "FF_pp": 100 * m["FF"],
        "PCE_pp": m["PCE_percent"],
    }


def two_terminal():
    """WB417 series operation. Z terminal open, JA = -JB, Vstack = VA - VB."""
    top, bottom, counts = _branches(WB, 2.3, 1)
    stack = series_curve((top, bottom))
    result = _one_sun(stack)
    ja, jb, va, vb = _maps(WB, "V")
    selected = (ja == -jb) & (jb >= 0) & np.isfinite(va + vb)
    # Increasing delivered current. Use the measured grid peak as the reference.
    i = jb[selected][::-1]
    v = (va - vb)[selected][::-1]
    if i[0] != 0 or v[-1] >= 0 or np.any(np.diff(v) >= 0):
        raise ValueError("Incomplete measured series branch")
    jsc = float(np.interp(0, v[::-1], i[::-1]))
    peak = float(np.max(i * v))
    measured = {
        "Voc_V": float(v[0]),
        "Jsc_mA_cm2": jsc,
        "FF_pp": 100 * peak / (v[0] * jsc),
        "PCE_pp": peak,
    }
    interior = (i >= 0.1 * jsc) & (i <= 0.9 * jsc)
    residual = _predict(stack, -i / 1000) - v
    generation = (v >= 0) & np.isfinite(residual)
    oc = (ja == 0) & (jb == 0)
    contributions = {
        "top_V": float(_predict(top, 0) + vb[oc].item()),
        "bottom_V": float(_predict(bottom, 0) - va[oc].item()),
    }
    errors = {k: float(abs(m - result[k])) for k, m in measured.items()}
    errors["voltage_rmse_V"] = _rmse(residual[interior])
    return {
        "device": WB,
        "input": counts,
        "measured": measured,
        "assembled": result,
        "Voc_signed_residuals": contributions,
        "interior_points": int(interior.sum()),
        "generating_points": int((v >= 0).sum()),
        "covered_generating_points": int(generation.sum()),
        "generating_rmse_V": _rmse(residual[generation]),
        "errors": errors,
    }


def three_terminal():
    """MS874 like-polarity outputs. Score only the independent current sweep."""
    r = 0.3
    top, bottom, counts = _branches(MS, r, -1)
    optimum = shared_contact((top, bottom), r)
    ja, jb, va, vb = _maps(MS, "V")
    generating = (ja >= 0) & (jb >= 0) & (va <= 0) & (vb <= 0)
    power = -ja * va - jb * vb
    peak = float(np.nanmax(power))
    drop = r * (ja + jb) / 1000
    a = drop - _predict(bottom, -ja / 1000)
    b = drop - _predict(top, -jb / 1000)
    covered = generating & np.isfinite(a + b)
    estimated = 100 * optimum["Pmp_W_cm2"] / SUN
    # Even after the contact term, a fixed JA does not uniquely determine VA.
    fixed = covered & (ja == 11)
    max_error = np.nanargmax(np.where(covered, abs(a - va), np.nan))
    outside = np.unique(ja[generating & ~covered]).tolist()
    return {
        "device": MS,
        "input": counts,
        "generating_points": int(generating.sum()),
        "covered_generating_points": int(covered.sum()),
        "uncovered_JA_mA_cm2": outside,
        "VA_at_JA_11_contact_corrected_span_V": float(np.ptp((va - drop)[fixed])),
        "worst_VA": {
            "JA_mA_cm2": float(ja.flat[max_error]),
            "JB_mA_cm2": float(jb.flat[max_error]),
            "measured_V": float(va.flat[max_error]),
            "predicted_V": float(a.flat[max_error]),
        },
        "measured_PCE_percent": peak,
        "assembled_PCE_percent": estimated,
        "assembled_operating_point": optimum,
        "sampled_model_peak_mW_cm2": float(np.max((-ja * a - jb * b)[covered])),
        "errors": {
            "PCE_pp": abs(peak - estimated),
            "VA_rmse_V": _rmse((a - va)[covered]),
            "VB_rmse_V": _rmse((b - vb)[covered]),
        },
    }


def four_terminal():
    """MR281 predeployment lab curves, STC table and AM1.5G EQE integrals."""
    folder = HERE / "nlr"
    measured = {}
    with (folder / "MR281_igor_STC.csv").open(newline="") as f:
        for key, _, top, bottom in list(csv.reader(f))[3:]:
            measured[key] = [float(top), float(bottom)]
    keys = {"Voc_V": "voc", "Jsc_mA_cm2": "jsc", "FF_pp": "FF", "PCE_pp": "eta"}
    curves, stc, raw = [], [], []
    for port in range(2):
        data = np.genfromtxt(
            folder / "MR281_igor_IV.csv",
            delimiter=",",
            skip_header=1,
            usecols=(2 * port, 2 * port + 1),
        )
        curve = data[np.isfinite(data).all(axis=1)]
        curve[:, 1] /= 1000
        raw.append(
            {
                "samples": len(curve),
                "Jsc_at_zero_mA_cm2": float(
                    -1000 * curve[np.abs(curve[:, 0]) < 1e-12, 1].item()
                ),
                "sampled_Pmp_mW_cm2": float(np.max(-1000 * curve[:, 0] * curve[:, 1])),
            }
        )
        curves.append(_one_sun(curve))
        stc.append({k: measured[row][port] for k, row in keys.items()})
    errors = {
        "max_" + k: max(abs(ref[k] - m[k]) for ref, m in zip(stc, curves))
        for k in ("Voc_V", "Jsc_mA_cm2", "FF_pp")
    }
    assembled = sum(c["PCE_pp"] for c in curves)
    reference = sum(measured["eta"])
    errors["PCE_pp"] = abs(assembled - reference)

    with (folder / "MR281_igor_EQE.csv").open(newline="") as f:
        rows = list(csv.reader(f))
    wl, photons = np.asarray(standard_spectrum()).T
    eqe = np.array([row[:5] for row in rows[5:]], float)
    spectral = {}
    for label, reported, values in zip(rows[0][1:5], rows[2][1:5], eqe[:, 1:].T):
        response = np.interp(wl, eqe[:, 0], values, left=0, right=0)
        integrated = float(1000 * Q * np.dot(photons, response))
        spectral[label] = {"reported": float(reported), "integrated": integrated}
    errors["max_spectral_Jsc_mA_cm2"] = max(
        abs(x["integrated"] - x["reported"]) for x in spectral.values()
    )
    return {
        "device": "MR281",
        "measured_STC": stc,
        "direct_samples": raw,
        "from_IV": curves,
        "reference_sum_PCE_percent": reference,
        "assembled_PCE_percent": assembled,
        "AM15G_mA_cm2": spectral,
        "errors": errors,
    }


def assess():
    sources = verify_sources()
    criteria = json.loads((HERE / "criteria.json").read_text())
    cases = {}
    for run in (two_terminal, three_terminal, four_terminal):
        case = cases[run.__name__] = run()
        limits = case["limits"] = criteria[run.__name__]
        errors = case["errors"]
        if (
            errors.keys() != limits.keys()
            or not np.isfinite(list(errors.values())).all()
        ):
            raise ValueError("Missing or invalid acceptance result")
        case["failed"] = [k for k in limits if errors[k] > limits[k]]
    return {
        "sources_verified": sources,
        "passed": all(not c["failed"] for c in cases.values()),
        "cases": cases,
    }


if __name__ == "__main__":
    evidence = assess()
    print(json.dumps(evidence, indent=2, allow_nan=False))
    raise SystemExit(0 if evidence["passed"] else 1)
