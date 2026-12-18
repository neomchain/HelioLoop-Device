"""Never use the counterfactual drive as a substitute for the physical audit."""

import numpy as np
import pytest
from validation.flux.run import CASES, CRITERIA, LIMITS, compare


@pytest.mark.parametrize("name", CASES)
def test_mixed_form_and_voltage_convention(name):
    report = compare(name)
    assert len(report["samples"]) == CRITERIA["points_per_case"]
    assert 0 <= report["max_check_ratio"] <= 1
    for row in report["samples"]:
        assert all(np.all(np.isfinite(x)) for k, x in row.items() if k != "scan")
    # All raw G comparisons remain in the report. The diagnostic uses the
    # independently exported complex Z to avoid confusing a floor with a sign.
    split = report["errors"]["split_reservoir_diagnostic"]
    signed = report["signed_probe_errors"]["split_reservoir_diagnostic"]
    for key in ("Cv_nF_cm2", "Gv_S_cm2", "Cf_nF_cm2", "Gf_S_cm2"):
        err = signed[key] if key in signed else split["native_" + key]
        assert err <= LIMITS["scaps_targets"]["native_" + key]
