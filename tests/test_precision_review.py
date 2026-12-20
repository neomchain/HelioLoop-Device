"""Independent analytic check of DC face-current precision under finite bias."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.constants import Boltzmann, elementary_charge

from helioloop_device import ConvergenceError, Device, Layer, Project

MODES = ("raw_A_cm2", "rounded_A_cm2", "linearized_A_cm2")
STEPS = (0.0005, 0.001, 0.002, 5e-10)


def slab(sign):
    layer = Layer("Si", 4.0, sign * 1e14, traps=())
    p = Project("ohmic", (layer,), cells_per_layer=320, mesh_grading=1.6, spectrum=())
    vt = Boltzmann * p.temperature / elementary_charge
    product = layer.nc * layer.nv * np.exp(-layer.eg / vt)
    majority = (abs(layer.doping) + np.sqrt(layer.doping**2 + 4 * product)) / 2
    minority = product / majority
    n, h = (majority, minority) if sign > 0 else (minority, majority)
    slope = (
        elementary_charge * (layer.mu_n * n + layer.mu_p * h) / (layer.width_um * 1e-4)
    )
    return Device(p), sign * 0.1, slope


def observation(device, center, conductance, step):
    currents = []
    for k in (-2, -1, 1, 2):
        voltage = center.internal_v + k * step
        state = device.solve(voltage, 0, center)
        before = state.variables.copy()
        terminal = device.terminal(state)
        row = device.current_precision(state)
        np.testing.assert_array_equal(state.variables, before)
        assert device.terminal(state) == terminal
        np.testing.assert_array_equal(row[MODES[0]], device.currents(state))
        assert row["scaled_linear_residual"] <= 1e-12
        assert row["step_thermal"] < device.project.tolerance
        trio = np.stack([row[key] for key in MODES])
        assert np.max(abs(trio - conductance * voltage)) < 1e-7
        assert np.max(abs(trio[0] - trio[2])) < 1e-7
        assert np.ptp(trio[2]) < 1e-7
        currents.append(trio)
    minus2, minus1, plus1, plus2 = currents
    # Pair positive and negative offsets before adding weighted differences.
    slopes = (8 * (plus1 - minus1) - (plus2 - minus2)) / (12 * step)
    return np.max(abs(slopes / conductance - 1), axis=1)


@pytest.mark.parametrize("sign", [1, -1])
def test_analytic_ohmic_slopes_at_finite_bias(sign):
    d, v, slope = slab(sign)
    state = d.solve(v, 0)
    for h in STEPS:
        relative = observation(d, state, slope, h)
        if h == STEPS[-1]:
            # A cancellation experiment. Keep all three measured errors visible.
            print(f"tiny-step slab sign={sign}, {MODES} relative errors {relative}")
            assert relative[-1] <= 1e-5
        else:
            assert max(relative) <= 1e-9


def test_precision_rejects_unconverged_contact():
    d, v, _ = slab(1)
    state = d.solve(v, 0)
    altered = state.variables.copy()
    altered[-1] += 0.1
    with pytest.raises(ConvergenceError, match="converged"):
        d.current_precision(replace(state, variables=altered))
