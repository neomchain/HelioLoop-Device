"""Recheck every prospective limit with both live and archived results."""

import json

from validation.extensions.run import HERE, LIMITS, evaluate


def test_extension_limits():
    recorded = json.loads((HERE / "results.json").read_text(encoding="utf8"))
    for values in (recorded, evaluate()):
        assert set(values) == set(LIMITS) - {"scope"}
        for key, error in values.items():
            assert 0 <= error <= LIMITS[key], (key, error, LIMITS[key])
