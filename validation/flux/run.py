"""Separate AC reference in density, potential-drop and face-current variables.

Only for the archived uniform homojunctions with finite contact speeds and
one neutral SRH level. Shares DC solutions, no HelioLoop AC operators.
"""

from dataclasses import replace
import json
from pathlib import Path
import numpy as np
from scipy.constants import elementary_charge as q, epsilon_0
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

from helioloop_device import Device, LinearResponse, Project, sweep
from validation.audit import CASES, HERE, LIMITS

CRITERIA = json.loads(Path(__file__).with_name("criteria.json").read_text())


def bernoulli(x):
    """B(x) and d ln B(x)/dx, regularized at the origin."""
    small = abs(x) < 1.0e-3
    z = np.where(small, 1.0, x)
    b = np.where(
        small, 1 - x / 2 + x * x / 12 - x**4 / 720 + x**6 / 30240, z / np.expm1(z)
    )
    derivative = np.where(
        small, -0.5 - x / 12 + x**3 / 720 - x**5 / 30240, 1 / z + 1 / np.expm1(-z)
    )
    return b, derivative


def flux_solution(d, state, frequency):
    """Solve for all face fluxes under two different boundary conditions.

    Returns columns for equipotential reservoirs and a deliberately split
    right reservoir (hole electrochemical drive held fixed). No fitting.
    """
    project = d.project
    layer = project.layers[0]
    (trap,) = layer.traps
    if (
        any(
            replace(t, doping=layer.doping, name=layer.name, width_um=layer.width_um)
            != layer
            for t in project.layers
        )
        or trap.density
        or trap.distribution != "single"
        or project.series
        or project.shunt_conductance
        or layer.profiles
        or layer.radiative
        or layer.auger_n
        or layer.auger_p
        or project.interface_traps
        or project.thermionic
        or project.barriers
        or layer.multivalent
    ):
        raise ValueError("This reference is specialized to the archived controls")
    v = d.vt
    u, fn, fp = state.variables.reshape(-1, 3).T
    n = layer.nc * np.exp((layer.chi - d.reference) / v + u + fn)
    p = layer.nv * np.exp((d.reference - layer.chi - layer.eg) / v - u - fp)
    ni = np.sqrt(layer.nc * layer.nv) * np.exp(-layer.eg / (2 * v))
    srh_den = trap.tau_p * (n + ni * np.exp(trap.offset_ev / v)) + trap.tau_n * (
        p + ni * np.exp(-trap.offset_ev / v)
    )
    rec = (n * p - ni**2) / srh_den
    rn = n * (p - trap.tau_p * rec) / srh_den
    rp = p * (n - trap.tau_n * rec) / srh_den
    iw = 2j * np.pi * frequency
    # Unknowns per node: delta ln(n), delta ln(p). Per outgoing face:
    # delta potential drop in thermal units, delta Jn, delta Jp.
    N = len(n)
    size = 5 * N - 3
    rhs = np.zeros((size, 2), complex)
    rows, cols, vals = [], [], []

    def put(i, j, value):
        a, b, c = np.broadcast_arrays(i, j, value)
        rows.extend(a.ravel())
        cols.extend(b.ravel())
        vals.extend(c.ravel())

    I = np.arange(N - 1) * 5
    W = np.diff(u)
    Bp, Lp = bernoulli(W)
    Bm, Lm = bernoulli(-W)
    dx = np.diff(d.x)
    K = epsilon_0 / 100 * layer.eps * v / dx
    an = q * layer.mu_n * v / dx
    ap = q * layer.mu_p * v / dx
    # Analytic derivatives of SG face currents with density and field
    # independent. No differencing large majority currents at either terminal.
    put(I + 3, I + 3, 1.0)
    put(I + 3, I, an * n[:-1] * Bm)
    put(I + 3, I + 5, -an * n[1:] * Bp)
    put(I + 3, I + 2, -an * (n[1:] * Bp * Lp + n[:-1] * Bm * Lm))
    put(I + 4, I + 4, 1.0)
    put(I + 4, I + 1, -ap * p[:-1] * Bp)
    put(I + 4, I + 6, ap * p[1:] * Bm)
    put(I + 4, I + 2, -ap * (p[:-1] * Bp * Lp + p[1:] * Bm * Lm))
    s = slice(1, -1)
    j = I[1:]
    weight = q * d.width[s]
    put(j + 2, j + 2, K[1:])
    put(j + 2, j - 3, -K[:-1])
    put(j + 2, j, -weight * n[s])
    put(j + 2, j + 1, weight * p[s])
    put(j, j + 3, 1.0)
    put(j, j - 2, -1.0)
    put(j, j, -weight * (rn[s] + iw * n[s]))
    put(j, j + 1, -weight * rp[s])
    put(j + 1, j + 4, 1.0)
    put(j + 1, j - 1, -1.0)
    put(j + 1, j, weight * rn[s])
    put(j + 1, j + 1, weight * (rp[s] + iw * p[s]))
    # Kirchhoff voltage constraint and four signed Robin contact equations.
    put(2, I + 2, 1.0)
    rhs[2, :] = 1 / v
    for edge, site, node, sign, speed in (
        (0, 0, 0, 1, project.left_contact),
        (I[-1], size - 2, -1, -1, project.right_contact),
    ):
        put(site, edge + 3, 1.0)
        put(site, site, -sign * q * speed[0] * n[node])
        put(site + 1, edge + 4, 1.0)
        put(site + 1, site + 1, sign * q * speed[1] * p[node])
    rhs[-1, 1] = q * project.right_contact[1] * p[-1] / v
    matrix = coo_matrix((vals, (rows, cols)), shape=(size, size)).tocsc()
    scale = 1 / np.asarray(abs(matrix).sum(axis=1)).ravel()
    z = splu((diags(scale) @ matrix).tocsc()).solve(rhs * scale[:, None])
    total = -(z[I + 3] + z[I + 4]) + iw * K[:, None] * z[I + 2]
    return total


def compare(name, cells=40):
    path = HERE / "data" / name
    signed = json.loads((HERE / "acprobe" / "frequency.json").read_text())["samples"][
        name
    ]["rows"]
    p = replace(
        Project.load(path / "project.json"),
        statistics_convention="legacy-25.9mV",
        cells_per_layer=cells,
    )
    reverse = replace(
        p,
        layers=p.layers[::-1],
        rear_illumination=True,
        left_contact=p.right_contact,
        right_contact=p.left_contact,
    )
    d, r = Device(p), Device(reverse)
    rows = []
    errors = {
        k: {} for k in ("physical", "split_reservoir_diagnostic", "reversed_physical")
    }
    checks = []
    with np.load(path / "native.npz") as a, np.load(path / "reflected.npz") as b:
        for scan in ("cv", "cf"):
            grid = a[scan]
            bias = grid[:, 0] if scan == "cv" else np.zeros(1)
            states = sweep(d, bias)[1]
            reflected = sweep(r, -bias)[1]
            for k, (x, cap, g) in enumerate(grid):
                m = k if scan == "cv" else 0
                freq = 1.0e5 if scan == "cv" else x
                physical = LinearResponse(d, states[m]).admittance(freq)
                flipped = LinearResponse(r, reflected[m]).admittance(freq)
                flux = flux_solution(d, states[m], freq)
                direct, split = flux[-1]
                spread = np.max(abs(flux[:, 0] - direct))

                def cg(y):
                    return [float(y.imag / (2 * np.pi * freq) * 1e9), float(y.real)]

                row = dict(
                    internal_V=bias[m],
                    frequency_Hz=freq,
                    scan=scan,
                    native=[cap, g],
                    reflected=b[scan][k, 1:].tolist(),
                    physical=cg(physical),
                    flux=cg(direct),
                    split_reservoir_diagnostic=cg(split),
                    reversed_physical=cg(flipped),
                )
                if scan == "cf":
                    hz, _, _, zr, zi, _, _ = signed[k]
                    if not np.isclose(hz, freq, rtol=1e-7):
                        raise ValueError("Native probe frequencies differ")
                    row["signed_from_fresh_impedance"] = cg(1 / complex(zr, zi))
                for key, delta in (
                    ("complex_admittance", abs(physical - direct)),
                    ("current_spread", spread),
                    ("contact_reversal", abs(flipped - physical)),
                ):
                    bound = (
                        CRITERIA[key + "_absolute_S_cm2"]
                        + abs(direct) * CRITERIA[key + "_relative"]
                    )
                    checks.append(float(delta / bound))
                    row[key + "_error_S_cm2"] = float(delta)
                for method, err in errors.items():
                    for ref in ("native", "reflected"):
                        for quantity, value, datum in zip(
                            ("C", "G"), row[method], row[ref]
                        ):
                            unit = "nF_cm2" if quantity == "C" else "S_cm2"
                            key = f"{ref}_{quantity}{scan[-1]}_{unit}"
                            err[key] = max(err.get(key, 0.0), float(abs(value - datum)))
                rows.append(row)
    limits = {**LIMITS["scaps"], **LIMITS["scaps_targets"]}
    for k, v in LIMITS["scaps"].items():
        limits[k] = min(v, limits[k])
    signed_diagnostic = {}
    for method in ("physical", "split_reservoir_diagnostic"):
        diff = np.asarray(
            [
                np.subtract(row[method], row["signed_from_fresh_impedance"])
                for row in rows
                if row["scan"] == "cf"
            ]
        )
        signed_diagnostic[method] = dict(
            zip(("Cf_nF_cm2", "Gf_S_cm2"), np.max(abs(diff), axis=0))
        )
    return dict(
        max_check_ratio=max(checks),
        errors=errors,
        signed_probe_errors=signed_diagnostic,
        misses={
            m: [k for k, x in err.items() if x > limits[k]] for m, err in errors.items()
        },
        samples=rows,
    )


if __name__ == "__main__":
    print(json.dumps({k: compare(k) for k in CASES}, indent=2, allow_nan=False))
