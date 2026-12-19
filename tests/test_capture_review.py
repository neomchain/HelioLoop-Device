"""Exercise the independent synthetic capture controls on each platform."""

import itertools
import json
from dataclasses import replace

import numpy as np
import pytest
from scipy.constants import Boltzmann
from scipy.constants import elementary_charge as Q

from helioloop_device import Device, LinearResponse, Profile, Project
from validation.capture.run import (
    HERE,
    LIMITS,
    METHODS,
    OMEGA,
    graded_film,
    local_rates,
    mean_scale,
    verify,
)

RECORDED = json.loads((HERE / "results.json").read_text(encoding="utf8"))["errors"]


@pytest.mark.parametrize("method", METHODS, ids=lambda method: method.__name__)
def test_capture_review(method):
    errors = verify(method)
    assert set(errors) == set(RECORDED[method.__name__])


def test_capture_evidence_coverage():
    keys = [key for group in RECORDED.values() for key in group]
    assert set(RECORDED) == {method.__name__ for method in METHODS}
    assert len(keys) == len(set(keys))
    assert set(keys) == set(LIMITS) - {"description"}
    for group in RECORDED.values():
        for metric, value in group.items():
            assert 0 <= value <= LIMITS[metric]


def test_graded_multivalent_ac_including_inactive_region():
    """An inactive cell has no delayed response, but each active center keeps its poles."""
    profile = ((0, 0), (0.21, 0), (0.55, 1.7), (1, 0.5))
    film = graded_film()
    center = replace(film.multivalent[0], density_profile=profile)
    layer = replace(
        film,
        traps=(),
        multivalent=(center,),
        profiles=(Profile("trap_scale", ((0, 1.4), (1, 0.6))),),
    )
    edges = (0, 0.2, 0.4, 0.65, 1)
    device = Device(Project("AC grading", (layer,), mesh_fractions=(edges,)))
    y = np.tile([0.0, 1.4, -0.8], device.count)
    response = LinearResponse(device, replace(device.equilibrium(), variables=y))
    vt = Boltzmann * 300 / Q
    ni = 1e18 * np.exp(-0.96 / (2 * vt))
    n, p = ni * np.exp([1.4, 0.8])
    en = ni * np.exp(np.array([-0.032, 0.028]) / vt) / [1.5, 0.7]
    cn, cp = np.array([3e-8, 5e-8]), np.array([4e-8, 2e-8])
    *_, blocks = local_rates(cn * n, cp * p, cn * en, cp * ni**2 / en, 1)
    for omega, block in zip(OMEGA, blocks):
        delta = response.matrix(omega) - response.jac - 1j * omega * response.mass
        for j, (a, b) in enumerate(itertools.pairwise(edges), 1):
            cell = slice(3 * j, 3 * j + 3)
            actual = delta[cell, cell].toarray() / (Q * (b - a) * 0.9e-4 * 4e13)
            scale = mean_scale(profile, a, b) * (1.4 - 0.4 * (a + b))
            error = np.max(abs(actual - scale * block), axis=1) / np.max(
                abs(block), axis=1
            )
            assert np.max(error) <= LIMITS["AC_block_row_relative"]
