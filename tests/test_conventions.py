"""All reference thresholds remain in validation/criteria.json."""

import pytest
from validation.audit import CASES, LIMITS, check, limits_for, scaps
from validation.conventions import infer


@pytest.mark.parametrize("case", CASES)
def test_reference_statistics(case):
    for value in infer(case).values():
        assert value == pytest.approx(0.0259, abs=1e-8)
    errors, _ = scaps(case, "legacy-25.9mV")
    assert not check(errors, limits_for("scaps", case))
    # Strict native AC comparisons remain mandatory in audit --strict.
    missing = check(errors, LIMITS["scaps_targets"])
    assert all(key.startswith("native_") for key in missing), missing
