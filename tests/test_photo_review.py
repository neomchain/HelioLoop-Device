"""Check shared-beam attenuation and the independent carrier budgets."""

import json

import numpy as np
import pytest

from validation.photoreview.run import (
    HERE,
    LIMITS,
    METHODS,
    MID,
    A,
    B,
    experiment,
    populations,
    verify,
)

RECORDED = json.loads((HERE / "results.json").read_text(encoding="utf8"))["errors"]


@pytest.mark.parametrize("method", METHODS, ids=lambda method: method.__name__)
def test_photo_review(method):
    assert set(verify(method)) == set(RECORDED[method.__name__])


def test_photo_evidence_coverage():
    keys = [key for group in RECORDED.values() for key in group]
    assert set(RECORDED) == {method.__name__ for method in METHODS}
    assert len(keys) == len(set(keys))
    assert set(keys) == set(LIMITS) - {"description"}
    for group in RECORDED.values():
        for metric, value in group.items():
            assert 0 <= value <= LIMITS[metric]


def test_graded_thresholds_by_species_and_depth():
    """A 0.45 eV photon can promote only donor electrons and acceptor holes."""
    info, data = experiment(
        [A, B], np.array([0.45]), np.array([5e12]), np.full((1, 4), 1e-10)
    )
    assert (
        info["worst_spectral_balance_relative"]
        <= LIMITS["photon_budget_relative_to_incident"]
    )
    # The conduction threshold is 0.41 + 0.10 x for A.
    # The valence threshold is 0.39 + 0.10 x for B.
    for j, level in enumerate((A, B), 1):
        table = data[f"impurity_{j}"]
        np.testing.assert_allclose(table["density_cm3"], populations(level), rtol=2e-12)
        electron = table["conduction_excitation_cm3_s"]
        hole = table["valence_excitation_cm3_s"]
        enabled, disabled = (electron, hole) if j == 1 else (hole, electron)
        front = MID < (0.4 if j == 1 else 0.6)
        assert np.all(enabled[front] > 0)
        assert np.all(enabled[~front] == 0)
        assert np.all(disabled == 0)
