"""Checks for the separate archive analysis. The published PCE test stays unchanged."""

import numpy as np
import pytest

from validation.reconstruction.check import diagnose, resistance_bounds


def test_voltage_convention_does_not_resolve_curve():
    report = diagnose()
    assert report["stage6_grid_max_error_uV"] == pytest.approx([5.490, 5.044])
    terminal = report["terminal"]
    internal = report["internal_hypothesis"]
    assert terminal["linear_max_IV_mW_cm2"] == pytest.approx(32.2938094)
    assert internal["linear_max_IV_mW_cm2"] == pytest.approx(32.7561575)
    delta = internal["V_at_archived_peak"] - terminal["V_at_archived_peak"]
    assert delta == pytest.approx(0.02233)
    assert internal["full_RMSE_V"] > terminal["full_RMSE_V"]
    assert internal["through_archived_peak_RMSE_V"] < terminal["through_archived_peak_RMSE_V"]


def test_monotone_bounds_exclude_constant_resistance():
    bounds = diagnose()["constant_additive_resistance"]
    assert bounds["empty_intersection"]
    assert bounds["min_witness_mA_cm2"] == 18
    assert bounds["max_witness_mA_cm2"] == 21.4
    assert bounds["required_min_ohm_cm2"] == pytest.approx(0.67053693)
    assert bounds["required_max_ohm_cm2"] == pytest.approx(-22.3321885)


@pytest.mark.parametrize("resistance", [-5.0, 0.0, 5.0])
def test_monotone_bounds_include_known_constant_term(resistance):
    i = np.arange(12.0)
    v = 1.2 - 0.015 * i
    q = np.array([1.1, 5.5, 9.9])
    voltage = 2 * (1.2 - 0.015 * q) + 0.001 * q * resistance
    lo, hi = resistance_bounds([(i, v)] * 2, q, voltage)
    assert lo.max() <= resistance <= hi.min()
