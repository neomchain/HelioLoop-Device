"""Physical contact and absolute admittance checks, independent of native values."""

import numpy as np
import pytest
from scipy.constants import elementary_charge, epsilon_0
from scipy.sparse import csc_matrix

from helioloop_device import ConvergenceError, Device, Layer, LinearResponse, Project
from helioloop_device.ac import solve
from validation.admittance.run import failures, run


def test_admittance_controls():
    report = run()
    assert report["failures"] == [], report
    report["slab"]["slab_min_32_to_64_error_ratio"] = np.inf
    del report["controls"]["silicon"]["exchange_limit_ratio"]
    report["dynamic"]["dynamic_dc_limit_ratio"] = np.nan
    assert len(failures(report)) == 3


def test_two_cell_ohmic_and_per_contact_signs():
    layer = Layer(
        "ohmic", 1.0, 0.0, nc=1e18, nv=1e18, mu_n=5.0, mu_p=30.0, eg=0.7, traps=()
    )
    device = Device(Project("uniform", (layer,), cells_per_layer=2, spectrum=()))
    ac = LinearResponse(device, device.equilibrium())
    f = 4e6
    result = ac.terminals(f)
    assert result.frequency_Hz == f
    length = layer.width_um * 1e-4
    n = layer.nc * np.exp(-layer.eg / (2 * device.vt))
    for side in ("left", "right"):
        for carrier, mu in (("electron", layer.mu_n), ("hole", layer.mu_p)):
            expected = elementary_charge * n * mu / length
            assert getattr(result, side + "_" + carrier) == pytest.approx(
                expected, rel=1e-10
            )
        expected = 2j * np.pi * f * epsilon_0 * layer.eps / (100 * length)
        assert getattr(result, side + "_displacement") == pytest.approx(
            expected, rel=1e-10
        )
    np.testing.assert_allclose(
        result.face_drop_V, [0.25, 0.5, 0.25], atol=1e-12, rtol=0.0
    )
    np.testing.assert_allclose(result.electron_log_density, 0.0, atol=1e-12)
    np.testing.assert_allclose(result.hole_log_density, 0.0, atol=1e-12)
    for bad in (-1, np.nan, np.inf):
        with pytest.raises(ValueError):
            ac.terminals(bad)
    with pytest.raises(ValueError):
        ac.matrix(np.nan)


def test_invalid_small_signal_equations():
    for matrix in (
        [[0.0, 0.0], [0.0, 1.0]],
        [[1.0, 1.0], [2.0, 2.0]],
        [[1.0, 0.0], [0.0, np.nan]],
    ):
        with pytest.raises(ConvergenceError):
            solve(csc_matrix(matrix), np.ones(2))
