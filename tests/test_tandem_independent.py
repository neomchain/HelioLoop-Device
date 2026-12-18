"""Independent nonlinear circuit checks and upstream consistency diagnostics."""

import numpy as np
import pytest

from validation.tandem.diagnose import branch_peak, diagnose, envelope
from validation.tandem.independent import device_pair, mixed_diode


@pytest.mark.parametrize("case", [mixed_diode, device_pair])
def test_nonlinear_circuits(case):
    checks = case()
    assert all(checks["pass_by_quantity"].values()), checks


def test_bounds_include_exact_inverse():
    # A resolved ideal illuminated diode has V', V'', V''' strictly negative.
    q = np.linspace(-1, 20, 50)

    def v(i):
        return 0.05 * np.log1p((22 - i) / 0.001) - 0.001 * i

    x = np.linspace(0, 19, 10001)
    lower, monotone, concave, third = envelope(q, v(q), x)
    assert np.all(lower <= v(x))
    assert np.all(v(x) <= third)
    assert np.all(third <= concave)
    assert np.all(concave <= monotone)
    # V = 2 - I/10. The optimum is strictly between knots.
    assert branch_peak(
        np.array([-1.0, 8.0, 20.0]), np.array([2.1, 1.2, 0.0])
    ) == pytest.approx(10.0, abs=1e-13, rel=0.0)


def test_stage6_to_stage7_consistency_bounds():
    # This diagnosis is independent of the original strict PCE xfail.
    result = diagnose()
    limits = result["required_minimum_PCE_percent"]
    witness = result["largest_voltage_residual"]
    assert witness["even_allowing_0.05_mA_cm2_min_V"] > witness["published_V"] + 0.0005
    assert result["linear_independent_PCE_ceiling_with_roundoff_percent"] < limits
    assert (
        result["PCE_upper_bounds_percent"][
            "locally_concave_and_nonpositive_third_derivative"
        ]
        < limits
    )
    assert result["PCE_upper_bounds_percent"]["monotone"] > limits
