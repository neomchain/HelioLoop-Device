"""Recompute all controls and expose each outstanding miss as a strict xfail."""

import json

import numpy as np
import pytest

from validation.experimental import check

KNOWN_MISSES = {
    ("two_terminal", "Voc_V"): "WB417 open-circuit voltage shift",
    ("three_terminal", "VA_rmse_V"): "MS874 bottom voltage varies with top load",
    ("four_terminal", "max_Jsc_mA_cm2"): "MR281 bottom Jsc differs between files",
    ("four_terminal", "PCE_pp"): "MR281 STC sum exceeds IV reconstruction",
}


def _parameters():
    criteria = json.loads((check.HERE / "criteria.json").read_text())
    for name in ("two_terminal", "three_terminal", "four_terminal"):
        for quantity in criteria[name]:
            failure = KNOWN_MISSES.get((name, quantity))
            marks = [pytest.mark.xfail(reason=failure, strict=True)] if failure else []
            yield pytest.param(name, quantity, marks=marks)


@pytest.fixture(scope="module")
def report():
    return check.assess()


@pytest.mark.parametrize("name, quantity", list(_parameters()))
def test_experimental_limits(report, name, quantity):
    case = report["cases"][name]
    assert case["errors"][quantity] <= case["limits"][quantity]


def test_replay_matches_archive(report):
    previous = json.loads((check.HERE / "results.json").read_text())
    assert report["sources_verified"] == 13
    assert not report["passed"]
    for key, result in report["cases"].items():
        saved = previous["cases"][key]
        assert result["errors"] == pytest.approx(saved["errors"], abs=1e-10, rel=0)
        assert result["limits"] == saved["limits"]
        assert result["failed"] == saved["failed"]


def test_measured_sweeps(report):
    series = report["cases"]["two_terminal"]
    assert series["interior_points"] == 20
    assert series["generating_points"] == series["covered_generating_points"] == 25
    assert sum(series["Voc_signed_residuals"].values()) == pytest.approx(
        series["errors"]["Voc_V"]
    )
    shared = report["cases"]["three_terminal"]
    assert shared["generating_points"] == 764
    assert shared["covered_generating_points"] == 713
    assert shared["uncovered_JA_mA_cm2"] == [11.5, 12.0, 12.5]
    assert shared["VA_at_JA_11_contact_corrected_span_V"] == pytest.approx(0.0984)
    assert shared["measured_PCE_percent"] == pytest.approx(
        10.5 * 0.88687003 + 15 * 1.23555
    )


def test_raw_silicon_current_and_spectral_coverage(report):
    lab = report["cases"]["four_terminal"]
    assert [x["samples"] for x in lab["direct_samples"]] == [131, 101]
    assert lab["direct_samples"][1]["Jsc_at_zero_mA_cm2"] == pytest.approx(12.888)
    assert lab["measured_STC"][1]["Jsc_mA_cm2"] == pytest.approx(16.811)
    assert len(lab["AM15G_mA_cm2"]) == 4


def test_no_extrapolation():
    curve = np.array([[0.1, -0.011], [1, 0]])
    query = check._predict(curve, [-0.012, -0.011, 0, 0.001])
    np.testing.assert_allclose(query, [np.nan, 0.1, 1, np.nan])
