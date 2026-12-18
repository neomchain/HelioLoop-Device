"""Prospective analytic limits for finite barriers, time evolution and optical depth."""

from dataclasses import replace
import numpy as np
import pytest
from scipy.constants import elementary_charge, hbar, electron_mass, epsilon_0
from scipy.integrate import quad
from helioloop_device import (
    Barrier,
    Project,
    Layer,
    Device,
    silicon,
    trace,
    InterfaceTrap,
    condition,
    simulate_transient,
    Trap,
    photoionization,
)
from helioloop_device.experiment import experiment, templates, export_experiment
from helioloop_device.transient import Ion


@pytest.mark.parametrize("slope", [False, True])
def test_barrier_action_and_thermal_integral(slope):
    u, L, m, vt = 0.35, 1.9, 0.3, 0.026
    path = Barrier("intraband", "n", m, ((0, u), (L, 0 if slope else u)))

    def probability(e):
        k = np.sqrt(2 * m * electron_mass * elementary_charge * (u - e)) / hbar
        return np.exp(-2 * k * L * 1e-9 * (2 / 3 * (1 - e / u) if slope else 1))

    for e in (0.0, 0.07, 0.18, 0.29, 0.34999):
        assert path.transmission(e) == pytest.approx(probability(e), rel=1e-12)
    sub, over = path.components(vt)
    integral = quad(
        lambda e: probability(e) * np.exp(-e / vt) / vt, 0, u, epsabs=1e-15
    )[0]
    assert sub == pytest.approx(integral, rel=1.0e-9)
    assert over == pytest.approx(np.exp(-u / vt), rel=1.0e-14)
    assert path.transmission(u) == path.transmission(1.0) == 1.0


@pytest.mark.parametrize(
    "kind",
    ["left_contact", "right_contact", "capture_left", "capture_right", "intraband"],
)
def test_reciprocal_exchange_and_roundtrip(kind, tmp_path):
    b = Barrier(kind, "p", 0.5, ((0, 0.1), (0.5, 0.3), (1.0, 0)))
    p = replace(
        silicon(), barriers=(b,), left_contact=(1e6, 1e6), right_contact=(1e6, 1e6)
    )
    if kind.startswith("capture"):
        p = replace(p, interface_traps=(InterfaceTrap(1e6, 1e6, 1e6, 1e6, 0.55),))
    if kind == "intraband":
        p = replace(p, thermionic=((1e6, 1e6),))
    p.save(tmp_path / "test.json")
    assert Project.load(tmp_path / "test.json") == p
    d = Device(p)
    assert np.max(abs(d.currents(d.equilibrium()))) < 1e-10
    if kind.startswith("capture"):
        speed = getattr(d.exchange.interface_traps[0], "sp_" + kind.split("_")[1])
    elif kind == "intraband":
        speed = d.exchange.thermionic[0][1]
    else:
        speed = getattr(d.exchange, kind)[1]
    assert speed == pytest.approx(1e6 * sum(b.components(d.vt)))
    assert 0 < speed < 1e6
    state = d.solve(0.2)
    assert np.ptp(d.currents(state)) < 1.0e-8
    ref = Device(d.exchange)
    assert d.terminal(state) == pytest.approx(ref.terminal(ref.solve(0.2)), abs=1e-10)


def test_kinetics_conservation_and_exact_solution():
    p = replace(silicon(), cells_per_layer=8)
    a = Trap(1e-5, 1e-5, 0.05, 1e14, "donor")
    b = replace(a, offset_ev=-0.05, charge="acceptor")
    frozen, data = condition(
        p,
        0,
        a,
        b,
        [dict(attempt_s=2.0, activation_eV=0.0)],
        [dict(attempt_s=3.0, activation_eV=0.0)],
        [dict(seconds=1.0, steps=4, bias_V=0.0, light=0.0)],
        0.8,
    )
    expected = 0.4 + 0.4 * np.exp(-5 * data["time_s"])
    np.testing.assert_allclose(data["acceptor_fraction"], expected, rtol=1e-12)
    np.testing.assert_allclose(
        data["acceptor_cm3"] + data["donor_cm3"], a.density, rtol=1.0e-14
    )
    for level in frozen.layers[0].traps[-2:]:
        assert level.tau_n * level.density == pytest.approx(a.tau_n * a.density)
    assert frozen.layers[0].traps[:-2] == p.layers[0].traps


@pytest.mark.parametrize(
    "name",
    [
        "Defect conditioning",
        "Barrier transmission",
        "Electronic transient",
        "Optical defect excitation",
    ],
)
def test_new_protocols(name, tmp_path):
    p = replace(silicon(), cells_per_layer=12)
    spec = templates()[name]
    out = experiment(p, spec)
    export_experiment(tmp_path / "out", p, spec, out)
    if name == "Defect conditioning":
        conditioned = Project.load(tmp_path / "out" / "conditioned.json")
        assert len(conditioned.layers[0].traps) > len(p.layers[0].traps)
    for table in out["tables"].values():
        assert np.isfinite(np.asarray(list(table.values()), float)).all()


@pytest.mark.parametrize("rear", [True, False])
def test_depth_wavelength_quadrature_and_two_sources(rear, tmp_path):
    # Off-grid maximum at x/L=.37. Area = half the layer width times peak.
    grid = (
        (0, ((500, 0), (700, 0))),
        (0.37, ((500, 1e4), (700, 3e4))),
        (1, ((500, 0), (700, 0))),
    )
    layer = Layer("A", 1.0, 0.0, absorption_grid=grid)
    p = Project(
        "graded",
        (layer,),
        spectrum=((600, 1.0e17),),
        rear_illumination=rear,
        opposite_spectrum=((500, 4e16),),
        cells_per_layer=7,
        mesh_grading=1.1,
    )
    p.save(tmp_path / "case.json")
    assert Project.load(tmp_path / "case.json") == p
    d = Device(p)
    assert trace(d).transmittance[0] == pytest.approx(np.exp(-1.0), abs=2e-14)
    assert trace(d, opposite=True).transmittance[0] == pytest.approx(
        np.exp(-0.5), abs=2e-14
    )
    pairs = 1.0e17 * (-np.expm1(-1.0)) + 4e16 * (-np.expm1(-0.5))
    assert d.generation @ d.width == pytest.approx(pairs, rel=1e-13)
    assert "opposite_balance" in experiment(p, {"kind": "optics"})["tables"]


def test_electronic_displacement_and_coupled_ionic_continuity():
    p = Project("uniform", (Layer("film", 1.0, 0.0, traps=()),), cells_per_layer=8)
    data = simulate_transient(p, [0.0, 1.0e-7], [0.0, 0.01], 0.0, electronic=True)
    capacitance = epsilon_0 / 100 * p.layers[0].eps / 1e-4
    assert data["right_displacement_A_cm2"][-1] == pytest.approx(
        capacitance * 0.01 / 1.0e-7, rel=1.0e-9
    )
    ions = [Ion(0, 1, 2e14, 1e-9), Ion(0, -1, 1e14, 2e-9)]
    data = simulate_transient(
        p, [0.0, 0.1, 0.25], [0.0, 0.01, 0.02], 0.0, ions, electronic=True
    )
    assert np.max(data["current_spread_A_cm2"]) < 1.0e-11
    assert data["ion_1_centroid_um"][-1] < 0.5 < data["ion_2_centroid_um"][-1]


def test_carrier_storage_against_uniform_srh_ode():
    # With reflecting ends, n=p and a midgap trap, R=(n-ni)/(tau_n+tau_p).
    tau = 2.0e-6
    rate = 2.0e15
    p = Project(
        "storage",
        (Layer("film", 1.0, 0.0, traps=(Trap(tau / 2, tau / 2),)),),
        cells_per_layer=5,
        generation_profile=((0, rate), (1.0, rate)),
        left_contact=(0.0, 0.0),
        right_contact=(0.0, 0.0),
    )
    history = []
    times = np.linspace(0, tau, 6)
    simulate_transient(
        p,
        times,
        0.0,
        [0.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        snapshots=history,
        electronic=True,
    )
    for i, h in enumerate(history):
        exact = rate * tau * (1.0 - (1.0 + 1 / 5) ** (-i))
        for key in ("n_cm3", "p_cm3"):
            np.testing.assert_allclose(
                h[key][1:-1] - history[0][key][1:-1], exact, rtol=1.0e-7
            )


def test_photoionization_occupancy_and_photon_conservation():
    p = Project("impurity", (Layer("film", 2.0, 0.0, traps=()),), cells_per_layer=10)
    level = Trap(1.0e-6, 2.0e-6, 0.0, 2.0e13, "donor")
    sn = sp = 1.0e-13
    flux = 1.0e16
    out, data = photoionization(p, 0, level, [[1500.0, flux, sn, sp]], light=0.0)
    d = Device(p)
    tau = level.density * sn
    assert data["probe"]["transmitted_cm2_s"][0] / flux == pytest.approx(
        np.exp(-tau * 2.0e-4), abs=1.0e-13
    )
    assert out["photon_balance_relative"] < 1.0e-12
    assert out["max_current_spread_A_cm2"] < 1.0e-9
    a = data["nodes"]
    f = data["impurity"]["occupation"]
    mean = (
        flux
        * np.exp(-tau * np.arange(10) * 2.0e-5)
        * (-np.expm1(-tau * 2.0e-5))
        / (tau * 2.0e-5)
    )
    cn, cp = 1 / (level.tau_n * level.density), 1 / (level.tau_p * level.density)
    ni = d.ni[1:-1]
    capture = cn * a["n_cm3"][1:-1] + cp * ni + sp * mean
    release = cp * a["p_cm3"][1:-1] + cn * ni + sn * mean
    np.testing.assert_allclose(f, capture / (capture + release), rtol=1.0e-10)
    net = level.density * (
        (1.0 - f) * cn * a["n_cm3"][1:-1] - f * (cn * ni + sn * mean)
    )
    np.testing.assert_allclose(a["recombination_cm3_s"][1:-1], net, rtol=1.0e-8)


def test_subthreshold_photons_leave_dc_unchanged():
    p = replace(silicon(), cells_per_layer=12)
    t = Trap(1.0e-6, 1.0e-6, 0.0, 2.0e13, "donor")
    out, data = photoionization(
        p, 0, t, [[4000.0, 2.0e16, 1.0e-13, 1.0e-13]], bias_V=0.1
    )
    a, b = p.layers
    d = Device(replace(p, layers=(replace(a, traps=a.traps + (t,)), b)))
    assert out["J_A_cm2"] == pytest.approx(d.terminal(d.solve(0.1))[1], abs=1.0e-10)
    assert data["probe"]["transmitted_cm2_s"][0] == 2.0e16
    with pytest.raises(ValueError, match="subgap"):
        photoionization(p, 0, t, [[500.0, 1.0e16, 1.0e-14, 1.0e-14]])


def test_self_consistent_field_tilt_and_turning_point():
    from helioloop_device import field_emission

    b = Barrier("left_contact", "n", 0.25, ((0.0, 0.2), (4.0, 0.2)))
    # -1 MV/cm lowers a 0.2 eV barrier to zero in 2 nm.
    triangle = Barrier("left_contact", "n", 0.25, ((0.0, 0.2), (2.0, 0.0)))
    for field in (-1.0e6, 1.0e6):
        for e in (0.0, 0.1, 0.19):
            assert b.tilted(field).transmission(e) == pytest.approx(
                triangle.transmission(e), rel=1.0e-12
            )
    p = Project(
        "contact",
        (Layer("film", 0.01, 0.0, traps=()),),
        cells_per_layer=8,
        left_contact=(1.0e7, 1.0e7),
        barriers=(b,),
    )
    d, s, row = field_emission(p, 0.05, 0.0)
    field = d.profile(s)[1]["field_V_cm"][0]
    expected = sum(b.tilted(field).components(d.vt))
    assert d.exchange.left_contact[0] / 1.0e7 == pytest.approx(expected, rel=1.1e-8)
    assert row["iterations"] > 1
    assert np.ptp(d.currents(s)) < 1.0e-9
    assert (
        experiment(p, dict(kind="field_emission", bias_V=0.05, light=0.0))["summary"][
            "iterations"
        ]
        > 1
    )
