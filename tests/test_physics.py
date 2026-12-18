"""Independent checks of optional transport, charge and material models."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import quad

from helioloop_device import Device, Layer, LinearResponse, Project, Trap, silicon
from helioloop_device.engine import Q
from helioloop_device.model import InterfaceTrap, Profile


def test_graded_compensated_material(tmp_path):
    layer = Layer(
        "Compensated",
        0.8,
        0,
        profiles=(
            Profile("donors", [[0, 1e17], [1, 1e15]], "exponential"),
            Profile("acceptors", ((0, 0), (1, 1e16)), "gaussian", 0.5, 0.2),
            Profile("eps", ((0, 9), (0.3, 12), (1, 13))),
            Profile("eg", ((0, 1.1), (1, 1.4))),
            Profile("mu_n", ((0, 150), (1, 80))),
            Profile("alpha", ((0, 5000), (1, 15000))),
        ),
    )
    project = Project("Grading", (layer,), cells_per_layer=9)
    project.save(tmp_path / "sample.json")
    assert project == Project.load(tmp_path / "sample.json")
    d = Device(project)
    u = d.x / d.x[-1]
    np.testing.assert_allclose(
        d.doping,
        10 ** (17 - 2 * u) - 1e16 * np.exp(-0.5 * ((u - 0.5) / 0.2) ** 2),
        atol=1e2,
        rtol=2e-14,
    )
    np.testing.assert_allclose(d.mu_n, 150 - 70 * u)
    np.testing.assert_allclose(d.eg, 1.1 + 0.3 * u)
    assert d.eps[1] == pytest.approx(9 + 10 * u[1])
    assert d.generation @ d.width == pytest.approx(
        project.spectrum[0][1] * (1 - np.exp(-0.8)), rel=1e-12
    )
    n, p, jn, jp, r = d.fields(d.equilibrium().variables)
    np.testing.assert_allclose(n * p, d.ni**2, rtol=1e-12)
    assert max(abs(jn)) == max(abs(jp)) == max(abs(r)) == 0
    assert np.ptp(d.currents(d.solve(0.05, 0.01))) < 1e-8


@pytest.mark.parametrize(
    "kind,lo,hi",
    [
        ("gaussian", -4, 4),
        ("uniform", -1, 1),
        ("exponential", -6, 6),
        ("tail", -6, 0),
        ("tail_up", 0, 6),
    ],
)
def test_energy_distributions_against_adaptive_integration(kind, lo, hi):
    t = Trap(2e-6, 5e-6, 0.03, 3e14, "acceptor", kind, 0.012, bins=24)
    d = Device(
        Project("Ensemble", (Layer("film", 1.0, 2e14, traps=(t,)),), cells_per_layer=4)
    )
    state = d.equilibrium()
    state.variables[1::3] += 0.6
    nodes, _ = d.profile(state)
    n, p = nodes["n_cm3"][1], nodes["p_cm3"][1]
    ni, vt = d.ni[1], d.vt

    def pdf(z):
        if kind == "gaussian":
            return np.exp(-(z**2) / 2)
        return 1.0 if kind == "uniform" else np.exp(-abs(z))

    def capture(z):
        shift = np.exp((t.offset_ev + z * t.width_ev) / vt)
        return (n / t.tau_n + ni / shift / t.tau_p) / (
            (n + ni * shift) / t.tau_n + (p + ni / shift) / t.tau_p
        )

    def rate(z):
        shift = np.exp((t.offset_ev + z * t.width_ev) / vt)
        return (n * p - ni**2) / (
            t.tau_p * (n + ni * shift) + t.tau_n * (p + ni / shift)
        )

    def average(fn):
        return quad(lambda z: fn(z) * pdf(z), lo, hi)[0] / quad(pdf, lo, hi)[0]

    assert sum(level.density for _, level in t.levels()) == pytest.approx(
        t.density, rel=1e-14
    )
    assert nodes["trap_1_occupation"][1] == pytest.approx(average(capture), rel=1e-10)
    assert nodes["trap_charge_cm3"][1] == pytest.approx(
        -t.density * average(capture), rel=1e-10
    )
    assert nodes["srh_cm3_s"][1] == pytest.approx(average(rate), rel=1e-10)


def test_ensemble_scaling_dc_ac_and_recombination_budget():
    t = Trap(2e-6, 7e-6, 0.05, 1e14, "donor", "uniform", 0.02, bins=3)
    p = silicon()
    base = replace(
        p.layers[-1], traps=(t,), radiative=1e-10, auger_n=2e-29, auger_p=1e-30
    )
    graded = replace(base, profiles=(Profile("trap_scale", ((0, 3), (1, 3))),))
    scaled = replace(
        base,
        traps=(
            replace(t, density=3 * t.density, tau_n=t.tau_n / 3, tau_p=t.tau_p / 3),
        ),
    )
    curves = []
    for layer in graded, scaled:
        d = Device(
            replace(
                p,
                layers=(p.layers[0], layer),
                cells_per_layer=9,
                interface_traps=(InterfaceTrap(1e3, 2e3, 1e3, 2e3, 0.55),),
            )
        )
        s = d.solve(0.2, 0.3)
        nodes, _ = d.profile(s)
        parts = [
            nodes[f"{name}_cm3_s"]
            for name in ("srh", "interface", "radiative", "auger")
        ]
        assert all(x @ d.width > 0 for x in parts)
        np.testing.assert_allclose(sum(parts), nodes["recombination_cm3_s"], rtol=1e-12)
        ac = LinearResponse(d, s)
        curves.append([d.terminal(s)[1]] + [ac.admittance(f) for f in (1e3, 1e5, 1e7)])
    np.testing.assert_allclose(*curves, rtol=2e-8)


def test_ac_gauge_equivalence_with_asymmetric_contacts():
    # Two numerically distinct formulations must describe the same potential
    # difference. Use the legacy right-side drive as the reference here.
    p = replace(
        silicon(),
        cells_per_layer=12,
        left_contact=(1e6, None),
        right_contact=(None, 2e6),
    )
    d = Device(p)
    ac = LinearResponse(d, d.solve(0.2, 0.3))
    right = np.zeros_like(ac.drive)
    right[-3:] = np.array([1.0, -1.0, 0.0]) / d.vt
    for f in (0.0, 1e3, 1e6):
        y = ac._response(2 * np.pi * f, right)
        np.testing.assert_allclose(ac.admittance(f), y, rtol=1e-6, atol=1e-10)


def test_fixed_sheet_charge_gauss_law_and_detailed_balance():
    ns = -2e11
    d = Device(
        replace(
            silicon(), sheet_charge=(ns,), cells_per_layer=15, thermionic=((1e5, 3e5),)
        )
    )
    s = d.equilibrium()
    u = s.variables[::3]
    n, p, jn, jp, rec = d.fields(s.variables)
    assert max(abs(jn)) == max(abs(jp)) == max(abs(rec)) == 0
    assert d.fixed_charge @ d.width == pytest.approx(ns, rel=1e-14)
    flux = d.flux_factor * np.diff(u)
    assert abs(flux[-1] - flux[0] + Q * ((p - n + d.doping) @ d.width + ns)) < 1e-15
    assert np.ptp(d.currents(d.solve(-0.05, 0.25))) < 1e-8


def test_thermionic_linear_resistance_and_barrier_penalty():
    layer = Layer("Film", 0.5, 1e15, traps=())
    sn, sp = 1e4, 3e5
    p = Project("Barrier", (layer, layer), cells_per_layer=6, thermionic=((sn, sp),))
    d = Device(p)
    s = d.equilibrium()
    n, h, *_ = d.fields(s.variables)
    expected = Q * (
        n[0] / (d.x[-1] / layer.mu_n + d.vt / sn)
        + h[0] / (d.x[-1] / layer.mu_p + d.vt / sp)
    )
    assert LinearResponse(d, s).admittance(0).real == pytest.approx(expected, rel=2e-10)
    # At fixed potentials and negligible bulk resistance the uphill
    # electron current is reduced by the Boltzmann factor of the barrier.
    currents = []
    for barrier in (0.0, 0.08):
        left = replace(layer, mu_n=1e12)
        right = replace(left, chi=left.chi - barrier)
        device = Device(replace(p, layers=(left, right)))
        y = np.zeros((device.count, 3))
        y[device.owner == 1, 1] = 0.2
        currents.append(device.fields(y.ravel())[2][device.faces[0]])
    assert currents[1] / currents[0] == pytest.approx(np.exp(-0.08 / d.vt), rel=1e-9)
    hetero = Device(replace(p, layers=(layer, replace(layer, chi=layer.chi - 0.08))))
    assert np.ptp(hetero.currents(hetero.solve(0.01, 0))) < 1e-7


def test_temperature_scaling_and_velocity_saturation():
    layer = Layer("Resistor", 0.8, 1e14, vsat_n=3e5, vsat_p=5e5)
    d = Device(
        Project(
            "Resistor",
            (layer,),
            temperature=375,
            reference_temperature=300,
            cells_per_layer=8,
        )
    )
    assert d.nc[0] == pytest.approx(layer.nc * 1.25**1.5)
    assert d.traps[0][1].tau_n == pytest.approx(1e-6 / np.sqrt(1.25))
    state = d.solve(0.08, 0)
    n, p, *_ = d.fields(state.variables)
    field = 0.08 / d.x[-1]
    j, slope = 0.0, 0.0
    for density, mu, sat in (
        (n[0], layer.mu_n, layer.vsat_n),
        (p[0], layer.mu_p, layer.vsat_p),
    ):
        factor = 1 + (mu * field / sat) ** 2
        j += Q * density * mu * field / np.sqrt(factor)
        slope += Q * density * mu / factor**1.5 / d.x[-1]
    np.testing.assert_allclose(d.currents(state), j, rtol=2e-8)
    assert LinearResponse(d, state).admittance(0).real == pytest.approx(slope, rel=2e-8)


def test_project_refuses_ambiguous_models():
    p = silicon()
    with pytest.raises(ValueError):
        replace(
            p,
            thermionic=((2e5, 5e5),),
            interface_traps=(InterfaceTrap(1, 1, 1, 1, 0.5),),
        )
    with pytest.raises(ValueError):
        replace(p.layers[0], profiles=(Profile("acceptors", ((0, 1e15), (1, 1e16))),))
    with pytest.raises(ValueError):
        Profile("mu_p", ((0, 100.0), (1, 0.0)))
    with pytest.raises(ValueError):
        Trap(distribution="gaussian")
    with pytest.raises(ValueError):
        Device(
            Project(
                "Gap",
                (
                    Layer(
                        "Si", 0.1, 0, traps=(Trap(distribution="tail", width_ev=0.2),)
                    ),
                ),
            )
        )
    for field, bad in (
        ("front_transmission", -0.1),
        ("rear_reflection", 1.01),
        ("rear_illumination", 1),
        ("front_reflection", np.nan),
        ("sheet_charge", (np.inf,)),
        ("thermionic", ((1, -1),)),
    ):
        with pytest.raises(ValueError):
            replace(p, **{field: bad})
