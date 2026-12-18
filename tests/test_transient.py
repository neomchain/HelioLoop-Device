"""Analytical and conservative checks of blocking ion dynamics."""

import itertools
from dataclasses import replace

import numpy as np
import pytest

from helioloop_device import Device, Layer, Project
from helioloop_device.engine import Q
from helioloop_device.transient import Ion, example, simulate


def slab(count=8):
    return Project(
        "Blocking film", (Layer("film", 1.0, 0.0, traps=()),), cells_per_layer=count
    )


def test_two_cell_analytic_relaxation_and_first_order_convergence():
    p = slab(2)
    d = Device(p)
    # In the very dilute limit the electrostatic potential is linear.
    # The two equal cells then form an exactly solvable two-site transfer ODE.
    bias = 0.04
    ion = Ion(0, 1, 1e3, 1e-9)
    w = bias / (2 * d.vt)
    decay = ion.diffusivity_cm2_s / d.width[1] ** 2 * w / np.tanh(w / 2)
    limit = 2 / (1 + np.exp(-w))
    exact = limit + (1 - limit) * np.exp(-decay)
    errors = []
    for dt in (0.5, 0.25, 0.125, 0.0625):
        history = []
        simulate(p, [0.0, 1.0], bias, 0.0, [ion], max_step_s=dt, snapshots=history)
        ratio = history[-1]["ion_1_cm3"][1] / ion.density_cm3
        backward_euler = limit + (1 - limit) * (1 + dt * decay) ** (-1 / dt)
        assert ratio == pytest.approx(backward_euler, abs=2e-9)
        errors.append(abs(ratio - exact))
    assert all(1.7 < a / b < 2.1 for a, b in itertools.pairwise(errors))
    assert errors[-1] < 0.004


def test_opposite_charge_multispecies_screening_and_gauss_law():
    p = slab(16)
    d = Device(p)
    species = [Ion(0, 1, 2e14, 2e-9), Ion(0, -1, 3e14, 1e-9)]
    history = []
    data = simulate(
        p, [0, 0.2, 0.8, 1.2], 0.04, 0.0, species, max_step_s=0.1, snapshots=history
    )
    assert data["ion_1_centroid_um"][-1] < 0.5 < data["ion_2_centroid_um"][-1]
    assert np.max(abs(history[-1]["potential_V"] - history[0]["potential_V"])) > 1e-4
    assert np.max(data["current_spread_A_cm2"]) < 1e-9
    for k, ion in enumerate(species, 1):
        np.testing.assert_allclose(
            data[f"ion_{k}_cm2"], ion.density_cm3 * 1e-4, rtol=1e-11
        )
    for profile in history:
        assert min(profile["ion_1_cm3"]) >= 0 and min(profile["ion_2_cm3"]) >= 0
        flux = d.flux_factor * np.diff(profile["potential_V"] / d.vt)
        net = profile["p_cm3"] - profile["n_cm3"] + profile["ion_charge_cm3"]
        assert np.max(abs(np.diff(flux) + Q * (d.width * net)[1:-1])) < 1e-15


def test_blocking_equilibrium_boltzmann_profile_and_mesh_convergence():
    results = []
    for count in (8, 16, 32):
        p = slab(count)
        d = Device(p)
        history = []
        data = simulate(
            p,
            [0.0, 2.0, 4.0],
            0.04,
            0.0,
            [Ion(0, 1, 1e3, 1e-7)],
            max_step_s=0.5,
            snapshots=history,
        )
        c = history[-1]["ion_1_cm3"][1:-1]
        u = history[-1]["potential_V"][1:-1] / d.vt
        np.testing.assert_allclose(c / c[0], np.exp(u[0] - u), atol=1e-9)
        # Compare with the continuum centroid of exp(-w*x/L).
        w = 0.04 / d.vt
        center = 1 / w - 1 / np.expm1(w)
        results.append(abs(data["ion_1_centroid_um"][-1] - center))
    assert results[0] > 3.8 * results[1] > 3.8**2 * results[2]
    assert results[-1] < 1.5e-4


def test_light_ramp_zero_field_and_recovery():
    p = slab()
    history = []
    data = simulate(
        p,
        [0.0, 1.0, 2.0, 3.0, 4.0],
        [0.0, 0.0, 0.02, 0.0, 0.0],
        [0.0, 0.0, 0.2, 0.0, 0.0],
        [Ion(0, 1, 1e13, 1e-9)],
        snapshots=history,
    )
    assert np.ptp(history[1]["ion_1_cm3"][1:-1]) < 0.1
    assert np.max(history[2]["generation_cm3_s"]) > 0
    assert np.max(history[3]["generation_cm3_s"]) == 0
    assert abs(data["ion_1_centroid_um"][-1] - 0.5) < abs(
        data["ion_1_centroid_um"][2] - 0.5
    )


def test_scan_hysteresis_and_rate_dependence():
    p, kw = example()
    a = simulate(p, **kw)
    kw["times_s"] = np.array(kw["times_s"]) / 10
    kw["max_step_s"] /= 10
    b = simulate(p, **kw)
    for values in a, b:
        assert np.max(values["current_spread_A_cm2"]) < 1e-7
        np.testing.assert_allclose(values["ion_1_cm2"], 1.2e11, rtol=1e-10)
        assert values["terminal_V"][1] == values["terminal_V"][-1]
        assert abs(values["J_A_cm2"][1] - values["J_A_cm2"][-1]) > 1e-6
    assert abs(a["J_A_cm2"][-1] - b["J_A_cm2"][-1]) > 1e-6


def test_invalid_protocol():
    good = Ion(0, 1, 1e15, 1e-10)
    for times, light, species, step in [
        ([1, 1], 1.0, [good], 1.0),
        ([0, 1], 1.0, [], 1.0),
        ([0, 1], -1.0, [good], 1.0),
        ([0, 1], 0.0, [good], 0.0),
        ([0, 1], 0.0, [replace(good, layer=1)], 1.0),
    ]:
        with pytest.raises(ValueError):
            simulate(slab(), times, 0.0, light, species, max_step_s=step)
    with pytest.raises(ValueError):
        replace(good, charge=0)
