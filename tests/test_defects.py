"""Conservation, detailed balance and independent master-equation checks."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import expit

from helioloop_device import Device, Layer, LinearResponse, Project, Trap, silicon
from helioloop_device.engine import Q
from helioloop_device.model import InterfaceTrap, MultiTrap, Transition


@pytest.mark.parametrize("size", range(3, 8))
def test_full_master_equation(size, tmp_path):
    levels = tuple(
        Transition(x, 2e-8 * (j + 1), 4e-8 / (j + 1), 1.0 + j / 5)
        for j, x in enumerate(np.linspace(-0.04, 0.04, size - 1))
    )
    center = MultiTrap(3.5e13, 1, levels)
    film = Layer("Film", 1.0, 0.0, traps=(), multivalent=(center,))
    model = Project("Center", (film,), cells_per_layer=6)
    model.save(tmp_path / "center.json")
    assert Project.load(tmp_path / "center.json") == model
    d = Device(model)
    y = np.tile([0.1, 1.2, -2.0], d.count)
    detail = {}
    n, p, *_ = d.fields(y, detail)
    # Full-state rate generator, with neither log ratios nor cumulative populations.
    G = np.zeros((size, size))
    D = np.zeros((size, 3))
    electron = np.zeros(size)
    hole = np.zeros(size)
    rates = []
    for j, t in enumerate(levels):
        a = t.capture_n * n[1]
        b = t.capture_p * p[1]
        c = t.capture_n * d.ni[1] * np.exp(t.offset_ev / d.vt) / t.degeneracy
        e = t.capture_p * d.ni[1] * np.exp(-t.offset_ev / d.vt) * t.degeneracy
        rates.append((a, b))
        G[j : j + 2, j : j + 2] += np.array([[-a - e, b + c], [a + e, -b - c]])
        electron[j : j + 2] += [a, -c]
        hole[j : j + 2] += [-e, b]
    stationary = -G
    stationary[-1] = 1
    w = np.linalg.solve(stationary, np.eye(size)[-1])
    actual = np.array(
        [detail[f"center_1_state_{s}_occupation"][1] for s in range(size)]
    )
    np.testing.assert_allclose(actual, w, rtol=0, atol=1e-11)
    assert abs(actual.sum() - 1) < 1e-13
    for rate in (electron, hole):
        assert detail["srh_cm3_s"][1] == pytest.approx(
            center.density * (rate @ w), rel=1e-9
        )
    charge = center.initial_charge - np.arange(size)
    assert d.trap_charge(n, p)[0][1] == pytest.approx(
        center.density * (charge @ w), rel=1e-10
    )
    for j, (a, b) in enumerate(rates):
        dn, dp = a * w[j], b * w[j + 1]
        D[j + 1] += [dn + dp, dn, dp]
        D[j] -= [dn + dp, dn, dp]
    mode = d.multivalent[0].linearize(n, p, Q * d.width)
    static = np.linalg.solve(stationary, np.vstack((D[:-1], np.zeros(3))))
    slopes = np.array([charge, -electron, hole])
    for omega in (1e2, 1e4, 1e7):
        dynamic = np.linalg.solve(1j * omega * np.eye(size) - G, D)
        target = slopes @ (dynamic - static)
        block = mode.correction(omega, (len(y), len(y))).toarray()[3:6, 3:6]
        np.testing.assert_allclose(
            block / (Q * d.width[1] * center.density), target, rtol=1e-8, atol=1e-10
        )


def test_single_transition_limit():
    t = Trap(2e-6, 7e-6, 0.05, 1e14, "donor")
    c = MultiTrap(
        t.density,
        1,
        (
            Transition(
                t.offset_ev, 1 / (t.tau_n * t.density), 1 / (t.tau_p * t.density)
            ),
        ),
    )
    project = replace(silicon(), cells_per_layer=10)
    original, base = project.layers

    def results(layer):
        d = Device(replace(project, layers=(original, layer)))
        s = d.solve(0.2, 0.3)
        ac = LinearResponse(d, s)
        return d.currents(s), [ac.admittance(x) for x in (0, 1e4, 1e7)]

    j0, y0 = results(replace(base, traps=(t,)))
    j1, y1 = results(replace(base, traps=(), multivalent=(c,)))
    np.testing.assert_allclose(j1, j0, rtol=0, atol=1e-9)
    np.testing.assert_allclose(y1, y0, rtol=1e-6, atol=1e-10)


def test_half_filled_interface_and_implicit_slope(tmp_path):
    film = Layer("film", 0.4, 0.0, eg=1.2, nc=1e18, nv=1e18, traps=())
    trap = InterfaceTrap(100.0, 500.0, 2000.0, 300.0, 0.6, 1e11, "donor")
    project = Project(
        "sheet",
        (film, film),
        cells_per_layer=8,
        interface_traps=(trap,),
        sheet_charge=(-5e10,),
    )
    project.save(tmp_path / "sheet.json")
    assert Project.load(tmp_path / "sheet.json") == project
    d = Device(project)
    state = d.equilibrium()
    profile, _ = d.profile(state)
    assert abs(profile["interface_occupation"][d.faces[0] + 1] - 0.5) < 1e-11
    assert abs(profile["interface_charge_cm3"] @ d.width - 5e10) < 1.0
    z = d.charged_interfaces[0].equilibrium
    u = state.variables[::3]
    h = 1e-4
    assert z(u)[1] == pytest.approx((z(u + h)[0] - z(u - h)[0]) / (2 * h), rel=1e-8)
    ac = LinearResponse(d, state)
    assert np.isfinite(ac.admittance(0))
    # With f=1/2, uniform DOS, flat bands and equal widths the face
    # conductances reduce to two series combinations for each species.
    ni = film.nc * np.exp(-film.eg / (2 * d.vt))
    i = d.faces[0]

    def conductance(speed, mu):
        return ni / (1 / speed + d.dx[i] / (8 * d.vt * mu))

    e = conductance(trap.sn_left + trap.sn_right, film.mu_n)
    p = conductance(trap.sp_left + trap.sp_right, film.mu_p)
    feedback = 2 + Q * trap.density / (8 * d.flux_factor[i])
    rate = (e + p) * feedback / trap.density
    source = np.tile([e + p, e, p], 2) / (4 * trap.density)
    slopes = Q * np.tile([-trap.density, e * feedback, p * feedback], 2) / 2
    actual, block, *_ = ac.trap_modes[0]
    assert actual[0] == pytest.approx(rate, rel=1e-9)
    np.testing.assert_allclose(block[0], np.outer(slopes, source / rate), rtol=1e-9)
    assert np.isfinite(ac.admittance(rate / (2 * np.pi)))


@pytest.mark.parametrize("kind", ["donor", "acceptor"])
def test_interface_conservation(kind):
    trap = InterfaceTrap(1000.0, 2000.0, 300.0, 500.0, 0.55, 1e11, kind)
    d = Device(
        replace(
            silicon(), cells_per_layer=12, interface_traps=(trap,), sheet_charge=(1e10,)
        )
    )
    dark = d.equilibrium()
    profile, _ = d.profile(dark)
    assert np.max(abs(profile["interface_cm3_s"])) == 0
    i = d.faces[0]
    w = d.dleft[i]
    u = dark.variables[::3]
    ns = (d.fixed_charge + profile["interface_charge_cm3"]) @ d.width
    face = (1 - w) * u[i] + w * u[i + 1] + Q * w * (1 - w) * ns / d.flux_factor[i]
    et = d.reference + max((-d.chi - d.eg)[i : i + 2]) + trap.above_ev
    assert abs(profile["interface_occupation"][i + 1] - expit(face - et / d.vt)) < 1e-11
    state = d.solve(0.1, 0.25)
    profile, _ = d.profile(state)
    assert profile["interface_cm3_s"] @ d.width > 0
    n, p, jn, jp, rec = d.fields(state.variables)
    flux = d.flux_factor * np.diff(state.variables[::3])
    charge = p - n + d.doping + d.fixed_charge + profile["interface_charge_cm3"]
    assert abs(flux[-1] - flux[0] + Q * (charge @ d.width)) < 1e-14
    source = Q * d.width * (rec - state.light * d.generation)
    assert np.max(abs(np.diff(jn) - source[1:-1])) < 1e-7
    assert np.max(abs(np.diff(jp) + source[1:-1])) < 1e-7
    assert np.ptp(jn + jp) < 1e-7
    ac = LinearResponse(d, state)
    # Independent DC differential check including the sheet charge feedback.
    # The four additional nonlinear solves do not use any AC matrix or gauge.
    h = 0.002

    def current(j):
        shifted = d.solve(state.internal_v + j * h, state.light, state)
        return d.terminal(shifted)[1]

    slope = (current(-2) - 8 * current(-1) + 8 * current(1) - current(2)) / (12 * h)
    np.testing.assert_allclose(ac.admittance(0), slope, rtol=1e-6, atol=1e-10)

    # Independently assemble the left terminal flux including displacement.
    for omega in (1e4, 1e7):
        matrix = (ac.jac + 1j * omega * ac.mass).toarray()
        for rate, block, rr, cc in ac.trap_modes:
            matrix[rr, cc] += (-1j * omega / (rate[0] + 1j * omega)) * block.ravel()
        row_scale = np.abs(matrix).sum(axis=1)
        # Shift the reference for all volumes beyond the interface.
        # Use the exact gauge symmetry on either side when taking A times
        # the step, to avoid cancellation at high-conductance contacts.
        step = np.tile([1.0, -1.0, -1.0], d.count) / d.vt
        cut = 3 * (i + 1)
        drive = np.empty_like(ac.drive, dtype=complex)
        drive[:cut] = -matrix[:cut, cut:] @ step[cut:]
        drive[cut:] = matrix[cut:, :cut] @ step[:cut]
        delta = spsolve(csc_matrix(matrix / row_scale[:, None]), drive / row_scale)

        def conduction(direction):
            _, _, n, p, _ = d.fields(state.variables + 1e-25j * direction)
            return -(n[0] + p[0]).imag / 1e-25

        left = conduction(delta.real) + 1j * conduction(delta.imag)
        left += 1j * omega * d.flux_factor[0] * (delta[3] - delta[0])
        np.testing.assert_allclose(
            ac.admittance(omega / (2 * np.pi)), left, rtol=1e-6, atol=1e-10
        )


def test_richardson_current(tmp_path):
    film = Layer("Film", 0.4, 0.0, mu_n=1e12, mu_p=1e12, traps=())
    right = replace(film, chi=film.chi - 0.08, eg=film.eg + 0.12, nc=2e18, nv=5e18)
    masses = (0.25, 0.8)
    project = Project(
        "barrier", (film, right), cells_per_layer=5, richardson_masses=(masses,)
    )
    project.save(tmp_path / "barrier.json")
    assert Project.load(tmp_path / "barrier.json") == project
    reduced = []
    for temperature in (275.0, 325.0, 400.0):
        d = Device(replace(project, temperature=temperature))
        y = np.zeros((d.count, 3))
        y[d.owner == 1, 1:] = 0.2
        _, _, jn, jp, _ = d.fields(y.ravel())
        i = d.faces[0]
        barriers = np.array(
            [d.reference - right.chi, right.chi + right.eg - d.reference]
        )
        activated = np.exp(-barriers / d.vt) * np.array(
            [np.expm1(0.2), -np.expm1(-0.2)]
        )
        reduced.append(np.array([jn[i], jp[i]]) / (activated * masses * temperature**2))
    np.testing.assert_allclose(reduced, 120.17, rtol=2e-4)
    np.testing.assert_allclose(np.array(reduced) / reduced[0], 1.0, rtol=1e-8)


def test_reject_ambiguous_models():
    with pytest.raises(ValueError):
        Transition(0.1, 0.0, 0.0)
    with pytest.raises(ValueError):
        InterfaceTrap(1.0, 1.0, 1.0, 1.0, 0.5, 1e11)
    with pytest.raises(ValueError):
        replace(silicon(), thermionic=((1e3, 1e3),), richardson_masses=((1.0, 1.0),))
    with pytest.raises(ValueError, match="outside"):
        Device(
            replace(
                silicon(),
                interface_traps=(
                    InterfaceTrap(1.0, 1.0, 1.0, 1.0, 2.0, 1e11, "donor"),
                ),
            )
        )
