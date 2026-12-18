"""Independent continuous and physical controls for the 0.3 review."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.constants import Boltzmann, c, epsilon_0, h
from scipy.constants import elementary_charge as Q
from scipy.integrate import solve_bvp

from helioloop_device import (
    Device,
    Layer,
    MultiTrap,
    Project,
    Transition,
    fit_jv,
    optimize_power,
    silicon,
    trace,
)
from helioloop_device.transient import Ion, simulate

HERE = Path(__file__).resolve().parent
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))
VT = 300 * Boltzmann / Q


def film(count):
    return Project(
        "electrolyte",
        (Layer("film", 1.0, 0.0, nc=1.0e19, nv=1.0e19, eg=2.0, traps=()),),
        cells_per_layer=count,
    )


def dilute():
    """Continuum blocking slab eigenfunctions after a voltage step."""
    count = 48
    t = 0.7
    voltage = 0.03
    ion = Ion(0, 2, 100.0, 1.0e-9)
    scaled = t * ion.diffusivity_cm2_s / 1.0e-8
    r = ion.charge * voltage / (2 * VT)

    # y=exp(r*x)c obeys y_t=y_xx-r² y and y_x+r y=0.
    def density(x):
        y = 2 * r * np.exp(-2 * r * x) / (-np.expm1(-2 * r))
        for n in range(1, 31):
            k = n * np.pi
            integral = 2 * r * ((-1) ** n * np.exp(r) - 1) / (k**2 + r**2)
            amplitude = 2 * integral / (1 + (r / k) ** 2)
            phi = np.cos(k * x) - r / k * np.sin(k * x)
            y += amplitude * phi * np.exp(-r * x - scaled * (k**2 + r**2))
        return y

    u, w = np.polynomial.legendre.leggauss(12)
    x = (np.arange(count)[:, None] + (u + 1) / 2) / count
    means = density(x) @ w / 2
    centroid = np.mean((x * density(x)) @ w / 2)
    assert abs(np.mean(means) - 1) < 1e-12
    snapshots = []
    result = simulate(
        film(count), [0.0, t], voltage, 0.0, [ion], max_step_s=0.01, snapshots=snapshots
    )
    actual = snapshots[-1]["ion_1_cm3"][1:-1] / ion.density_cm3
    return {
        "dilute_transient_number_over_initial": max(abs(actual - means)),
        "dilute_centroid_um": abs(result["ion_1_centroid_um"][-1] - centroid),
    }


def screening():
    """Nonlinear Poisson-Boltzmann equilibrium with conserved inventories."""
    project = film(80)
    number = 6e13
    voltage = 0.05
    coefficient = Q * number * 1.0e-8 / (project.layers[0].eps * (epsilon_0 / 100) * VT)

    def rhs(x, y, p):
        positive, negative = p[0] * np.exp(-y[0]), p[1] * np.exp(y[0])
        return np.array([y[1], coefficient * (negative - positive), positive, negative])

    def boundaries(a, b, p):
        return np.array([a[0], b[0] - voltage / VT, a[2], a[3], b[2] - 1, b[3] - 1])

    x = np.linspace(0, 1, 81)
    initial = np.array([voltage * x / VT, np.full_like(x, voltage / VT), x, x])
    bvp = solve_bvp(rhs, boundaries, x, initial, p=[1.0, 1.0], tol=1e-9, max_nodes=5000)
    assert bvp.success, bvp.message
    ions = [Ion(0, z, number, 1e-7) for z in (1, -1)]
    snapshots = []
    simulate(
        project, [0.0, 5.0], voltage, 0.0, ions, max_step_s=0.25, snapshots=snapshots
    )
    profile = snapshots[-1]
    u = bvp.sol(profile["x_um"])[0]
    errors = [
        max(
            abs(
                profile[f"ion_{i + 1}_cm3"][1:-1] / number
                - bvp.p[i] * np.exp(-ion.charge * u[1:-1])
            )
        )
        for i, ion in enumerate(ions)
    ]
    return {
        "screened_number_over_initial": max(errors),
        "screened_potential_V": max(abs(u * VT - profile["potential_V"])),
    }


def wave(indices, thickness, angle, pol, wavelength):
    """Match all tangential field amplitudes at once. Integrate Joule loss in each volume."""
    parallel = np.sin(np.deg2rad(angle))
    n = np.array([1, *indices, 1], complex)
    kz = np.sqrt(n * n - parallel**2)
    y = kz if pol == "s" else n * n / kz
    k0 = 2 * np.pi / wavelength

    def fields(i, z):
        phase = np.exp(1j * k0 * kz[i] * z)
        return np.array([[phase, 1 / phase], [y[i] * phase, -y[i] / phase]])

    # Amplitudes referenced to the start of each layer and each air boundary.
    match = np.zeros((2 * len(n), 2 * len(n)), complex)
    match[0, 0] = match[-1, -1] = 1.0
    for i, L in enumerate([0.0] + [np.sum(a) for a in thickness]):
        rows = slice(2 * i + 1, 2 * i + 3)
        match[rows, 2 * i : 2 * i + 2] = fields(i, L)
        match[rows, 2 * i + 2 : 2 * i + 4] = -fields(i + 1, 0.0)
    both = np.linalg.solve(match, np.eye(len(match))[:, [0, -1]])
    losses = []
    u, w = np.polynomial.legendre.leggauss(16)
    for i, volumes in enumerate(thickness, 1):
        depth = np.cumsum(volumes)[:, None] + volumes[:, None] * (u - 1) / 2
        phase = np.exp(1j * k0 * kz[i] * depth[:, :, None])
        forward = phase * both[2 * i]
        backward = both[2 * i + 1] / phase
        intensity = abs(forward + backward) ** 2
        if pol == "p":
            intensity += abs(parallel / kz[i] * (forward - backward)) ** 2
        loss = k0 * (n[i] ** 2).imag / y[0].real * np.einsum("ijk,j->ik", intensity, w)
        losses.extend(volumes[:, None] * loss / 2)
    return abs(both[[1, -2]]) ** 2, np.array(losses)


def coherent():
    indices = (1.82 + 0.02j, 2.53 + 0.085j, 1.61 + 0.013j)
    widths = (0.1, 0.32, 0.21)
    layers = tuple(
        Layer(f"film{i}", L, 0.0, refractive_index=((630.0, n.real, n.imag),))
        for i, (n, L) in enumerate(zip(indices, widths))
    )
    fractions = ((0.0, 0.2, 0.9, 1.0), (0.0, 0.15, 0.22, 0.75, 1.0), (0.0, 0.65, 1.0))
    volumes = [np.diff(x) * L * 1.0e3 for x, L in zip(fractions, widths)]
    angle = 44.0
    bins = ((507.0, 1.8e17), (712.0, 4.1e16))
    power = sum(h * c / (w * 1e-9) * count for w, count in bins)
    photons = sum(count for _, count in bins)
    escape, local, incident = [], [], []
    for pol in ("s", "p"):
        for reverse in (True, False):
            p = Project(
                "two beams",
                layers,
                spectrum=(bins[0],),
                opposite_spectrum=(bins[1],),
                rear_illumination=reverse,
                angle_deg=angle,
                polarization=pol,
                mesh_fractions=fractions,
            )
            d = Device(p)
            expected = np.zeros(len(d.width) - 2)
            for opposite, (wl, count) in enumerate(bins):
                port = opposite ^ reverse
                out, loss = wave(indices, volumes, angle, pol, wl)
                assert abs(out[:, port].sum() + loss[:, port].sum() - 1) < 1.0e-12
                expected += count * loss[:, port]
                traced = trace(d, opposite=bool(opposite))
                actual = np.array([traced.reflectance[0], traced.transmittance[0]])
                escape.append(max(abs(actual - out[[port, 1 - port], port])))
            local.append(max(abs((d.generation * d.width)[1:-1] - expected)) / photons)
            incident.append(abs(d.incident / power - 1))
    return {
        "optical_escape_fraction": max(escape),
        "optical_cell_loss_over_total_incident": max(local),
        "optical_total_power_relative": max(incident),
    }


def inverse():
    """Fit an external analytic uniform resistor with series and parallel parasitics."""
    mobility = 31.7
    layer = Layer("slab", 1.0, 1.0e13, mu_n=60.0, mu_p=10.0, traps=())
    p = Project("fit", (layer,), series=3.1, shunt_conductance=0.008, cells_per_layer=5)
    ni2 = layer.nc * layer.nv * np.exp(-layer.eg / VT)
    n = (layer.doping + np.sqrt(layer.doping**2 + 4 * ni2)) / 2
    conductance = Q * (mobility * n + layer.mu_p * ni2 / n) / (layer.width_um * 1.0e-4)
    slope = 1 / (p.series + 1 / (p.shunt_conductance + conductance))
    V = np.linspace(-0.04, 0.04, 13)
    fit = fit_jv(
        p, [-0.05, 0.0, 0.05], {"0.mu_n": [10.0, 70.0]}, np.c_[V, V * slope], light=0.0
    )
    assert fit["converged"], fit["message"]
    return {
        "fit_mobility_cm2_V_s": abs(fit["parameters"]["0.mu_n"] - mobility),
        "fit_rmse_A_cm2": fit["rmse_A_cm2"],
    }


def power(diagnostics=None):
    """A passive network can only reduce maximum power for a monotone branch."""
    p = replace(silicon(), cells_per_layer=8)
    v = np.linspace(-0.1, 0.7, 17)
    r, g = 0.21, 0.0002
    best = optimize_power(p, v, {"series": [r, 2.1], "shunt_conductance": [g, 0.001]})
    assert best["converged"], best["message"]
    d = Device(replace(p, series=r, shunt_conductance=g))
    curve = np.array([d.terminal(d.solve(bias)) for bias in v])
    assert np.all(np.diff(curve, axis=0) > 0)
    grid = np.linspace(0.0, curve[-1, 0], 500001)
    # A uniform grid alone can miss a cusp. Include all original voltage
    # samples and bound any remaining error by the interpolation remainder
    # |P''| h²/8, since J is affine between consecutive samples.
    interpolated = np.max(-grid * np.interp(grid, *curve.T))
    sampled = np.max(-curve[:, 0] * curve[:, 1])
    peak = max(sampled, interpolated)
    largest_slope = np.max(np.diff(curve[:, 1]) / np.diff(curve[:, 0]))
    upper = peak + largest_slope * (grid[1] - grid[0]) ** 2 / 4
    reported = best["metrics"]["Pmp_W_cm2"]
    if diagnostics is not None:
        diagnostics.update(
            uniform_grid_peak_W_cm2=interpolated,
            uniform_grid_spacing_V=grid[1] - grid[0],
            sampled_curve_peak_W_cm2=sampled,
            reported_W_cm2=reported,
            upper_W_cm2=upper,
        )
    return {
        "optimum_series_ohm_cm2": abs(best["parameters"]["series"] - r),
        "optimum_shunt_S_cm2": abs(best["parameters"]["shunt_conductance"] - g),
        "optimum_power_W_cm2": max(abs(peak - reported), abs(upper - reported)),
    }


def four_state():
    """Compare eliminated relaxation modes to a normalized all-state generator."""
    transitions = (
        Transition(-0.036, 2.0e-8, 1.0e-8, 1.5),
        Transition(0.003, 5.0e-8, 4.0e-8, 0.5),
        Transition(0.062, 1.0e-8, 3.0e-8, 2.1),
    )
    trap = MultiTrap(1.0e14, 1, transitions)
    layer = Layer("film", 1.0, 0.0, traps=(), multivalent=(trap,))
    d = Device(Project("center", (layer,), cells_per_layer=2))
    ni = np.sqrt(layer.nc * layer.nv) * np.exp(-layer.eg / (2 * VT))
    n, p = 3.4 * ni, 2.7 * ni
    mode = d.multivalent[0].linearize(
        np.full(d.count, n), np.full(d.count, p), Q * d.width
    )
    an = []
    ap = []
    en = []
    ep = []
    for t in transitions:
        an.append(t.capture_n * n)
        ap.append(t.capture_p * p)
        en.append(t.capture_n * ni * np.exp(t.offset_ev / VT) / t.degeneracy)
        ep.append(t.capture_p * ni * np.exp(-t.offset_ev / VT) * t.degeneracy)
    an, ap, en, ep = map(np.asarray, (an, ap, en, ep))
    G = np.diag(an + ep, -1) + np.diag(ap + en, 1)
    G -= np.diag(G.sum(axis=0))
    normalized = G.copy()
    normalized[-1] = 1
    probabilities = np.linalg.solve(normalized, [0, 0, 0, 1])
    drive = an[:, None] * probabilities[:-1, None] * [1, 1, 0] + ap[
        :, None
    ] * probabilities[1:, None] * [1, 0, 1]
    forcing = np.vstack([np.zeros(3), drive]) - np.vstack([drive, np.zeros(3)])
    static = np.linalg.solve(normalized, np.vstack([-forcing[:-1], np.zeros(3)]))
    errors = []
    for omega in (1.0e2, 1.0e3, 1.0e5):
        delta = np.linalg.solve(1j * omega * np.eye(4) - G, forcing) - static
        expected = np.array(
            [
                (1 - np.arange(4)) @ delta,
                en @ delta[1:] - an @ delta[:-1],
                ap @ delta[1:] - ep @ delta[:-1],
            ]
        )
        correction = mode.correction(omega, (3 * d.count,) * 2).toarray()[3:6, 3:6]
        actual = correction / (Q * d.width[1] * trap.density)
        errors.extend(
            np.max(abs(actual - expected), axis=1) / np.max(abs(expected), axis=1)
        )
    return {"four_state_AC_row_relative": max(errors)}


METHODS = (dilute, screening, coherent, inverse, power, four_state)


def verify(method, diagnostics=None):
    errors = method(diagnostics) if method is power else method()
    for metric, value in errors.items():
        assert 0 <= value <= LIMITS[metric], (metric, value, LIMITS[metric])
    return errors


def report():
    diagnostics = {}
    result = {method.__name__: verify(method, diagnostics) for method in METHODS}
    keys = [key for group in result.values() for key in group]
    assert len(keys) == len(set(keys))
    assert set(keys) == set(LIMITS) - {"description"}
    return {"errors": result, "power_diagnostics": diagnostics}


if __name__ == "__main__":
    result = report()
    print(json.dumps(result, allow_nan=False, indent=2))
