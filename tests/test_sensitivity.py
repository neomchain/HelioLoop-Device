"""Global sensitivity acceptance tests, including known interaction strengths."""

from dataclasses import replace

import numpy as np
import pytest

from helioloop_device.model import silicon
from helioloop_device.variance import _indices, sobol


@pytest.mark.parametrize(
    ("function", "first", "total"),
    [
        (lambda x: 7 + x[0] + 2 * x[1], [0.2, 0.8, 0.0], [0.2, 0.8, 0.0]),
        # For X*Y with unit uniform marginals, V=7/144 and V(E[f|X])=3/144.
        (lambda x: x[0] * x[1], [3 / 7, 3 / 7, 0.0], [4 / 7, 4 / 7, 0.0]),
    ],
)
def test_known_variances(function, first, total):
    result = _indices(function, 3, 4096, 42)
    np.testing.assert_allclose(result["first_order"], first, atol=0.01, rtol=0.0)
    np.testing.assert_allclose(result["total_order"], total, atol=0.01, rtol=0.0)
    assert np.all(result["first_order_se"] >= 0)
    assert np.all(result["total_order_se"] >= 0)


def test_device_power_sensitivity_seeded_and_indexed():
    p = replace(silicon(), cells_per_layer=8)
    v = np.linspace(-0.05, 0.62, 21)
    bounds = {"series": [0.1, 1.5], "shunt_conductance": [0.0, 0.0001]}
    a = sobol(p, v, bounds, samples=128, seed=23)
    b = sobol(p, v, bounds, samples=128, seed=23)
    for key in a:
        np.testing.assert_array_equal(a[key], b[key])
    np.testing.assert_array_equal(a["parameter_index"], [1, 2])
    # This range of series losses dominates the small shunt-conductance range.
    assert a["first_order"][0] > 0.95
    assert a["total_order"][1] < 0.01
    assert a["total_order_se"][0] > 0


def test_invalid_bounds_and_unresolved_response():
    p = silicon()
    with pytest.raises(ValueError, match="nonzero"):
        _indices(lambda x: 1.0, 2, 64, 0)
    for bounds in (
        {},
        {"series": [1.0, 0.0]},
        {"series": [-1.0, 1.0]},
        {"01.doping": [1.0, 2.0]},
    ):
        with pytest.raises(ValueError):
            sobol(p, [0, 0.62], bounds)
    with pytest.raises(ValueError, match="power of two"):
        sobol(p, [0, 0.62], {"series": [0, 1]}, samples=25)
