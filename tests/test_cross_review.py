"""Run the independent 0.3 physical controls on all supported platforms."""

import json

import pytest

from validation.review.run import HERE, LIMITS, METHODS, verify

RECORDED = json.loads((HERE / "results.json").read_text(encoding="utf8"))["errors"]


@pytest.mark.parametrize("method", METHODS, ids=lambda method: method.__name__)
def test_independent_physics(method):
    errors = verify(method)
    assert set(errors) == set(RECORDED[method.__name__])


def test_review_protocol_coverage():
    """Ensure the release evidence and independent checks match all predeclared gates."""
    keys = [key for group in RECORDED.values() for key in group]
    assert set(RECORDED) == {method.__name__ for method in METHODS}
    assert len(keys) == len(set(keys))
    assert set(keys) == set(LIMITS) - {"description"}
    for group in RECORDED.values():
        for metric, value in group.items():
            assert 0 <= value <= LIMITS[metric]
