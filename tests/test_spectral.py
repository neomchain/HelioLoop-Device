"""Keep numerical agreement and physical provenance distinct."""

import json

import numpy as np
import pytest

from validation.spectral import check, superposition


def test_offline_spectral_reproduction():
    report = check.evaluate()
    previous = json.loads((check.HERE / "results.json").read_text(encoding="utf8"))
    assert report["provenance_gaps"] and not report["all_numerical"]
    assert set(report["tests"]) == set(previous["tests"])
    assert {k for k, v in report["tests"].items() if not v["numerical_pass"]} == {
        "cise_top",
        "cise_alone",
    }
    for k, v in report["tests"].items():
        assert v["numerical_pass"] == (abs(v["difference_mA_cm2"]) <= 0.55)
        for key in ("predicted_mA_cm2", "difference_mA_cm2"):
            np.testing.assert_allclose(
                v[key], previous["tests"][k][key], atol=1e-9, rtol=0
            )
    for k, v in report["iv"].items():
        for key in ("Voc_V", "Jsc_mA_cm2", "Pmax_mW_cm2", "FF_percent"):
            np.testing.assert_allclose(
                v[key], previous["iv"][k][key], atol=1e-9, rtol=0
            )


def test_unshifted_identity_and_no_extrapolation():
    x = np.array([-0.1, 0, 0.4, 0.55])
    j = np.array([-12.0, -10.0, -8.0, 1.0])
    response = (np.array([400.0, 900.0]), np.array([20.0, 80.0]))
    actual = superposition.predict((x, j), response, response)
    np.testing.assert_array_equal(actual[1], j)
    with pytest.raises(ValueError):
        check.operating_points(x[2:], j[2:])
    with pytest.raises(ValueError):
        superposition.necessary_shifts((x, j), {"Voc_V": 0.55, "Jsc_mA_cm2": 10.0})
    # The maximum required offset occurs strictly inside the interval.
    xv = np.array([0.0, 0.49, 0.5, 0.51, 0.55])
    jv = np.array([-9.0, -2.0, -6.0, -2.0, -1.0])
    result = superposition.necessary_shifts(
        (xv, jv), {"Voc_V": 0.50, "Jsc_mA_cm2": 3.0}
    )
    assert result["Voc_interval_mA_cm2"][1] == 6.0
    assert result["minimum_gap_mA_cm2"] == 0


def test_unchanged_injection_fails_despite_power():
    report = superposition.evaluate()
    record = json.loads(
        (check.HERE / "superposition_results.json").read_text(encoding="utf8")
    )
    assert report["pass"] == {
        "Jsc_mA_cm2": False,
        "Voc_V": False,
        "FF_pp": False,
        "PCE_pp": True,
    }
    for key, value in report["difference"].items():
        assert value == pytest.approx(record["difference"][key], abs=1e-9, rel=0)
    windows = report["constant_shift_conditions"]
    low = windows["Jsc_interval_mA_cm2"][0]
    high = windows["Voc_interval_mA_cm2"][1]
    assert low > high
    assert low - high == pytest.approx(windows["minimum_gap_mA_cm2"])
    assert report["max_abs_curve_mA_cm2"] >= abs(report["difference"]["Jsc_mA_cm2"])
