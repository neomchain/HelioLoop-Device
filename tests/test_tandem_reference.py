"""Distinguish regression of the interpolation from scientific acceptance."""

from pathlib import Path
from runpy import run_path

import pytest


@pytest.fixture(scope="module")
def comparison():
    script = Path(__file__).resolve().parents[1] / "validation" / "tandem" / "check.py"
    return run_path(str(script))["compare"]()


def test_published_curve_regression(comparison):
    accepted = comparison["pass_by_quantity"]
    assert all(accepted[k] for k in accepted if k != "PCE_percent")
    assert comparison["full_curve_points"] == 30
    # Reproduction of the measured discrepancy alone is a regression check.
    assert comparison["full_curve_rmse_V"] == pytest.approx(0.13893913674, abs=1e-9)


@pytest.mark.xfail(
    strict=True,
    reason="Stage-6 linear assembly misses stage-7 PCE by 0.4062 pp. See TANDEM.md",
)
def test_published_tandem_efficiency(comparison):
    assert comparison["pass_by_quantity"]["PCE_percent"]
