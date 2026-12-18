"""Analytical controls for grading and multi-edge analytical absorption."""

from dataclasses import replace
from math import exp, pi, sqrt

import numpy as np
import pytest
from scipy.constants import c, elementary_charge, h
from scipy.integrate import quad

from helioloop_device import Device, Layer, Profile, Project, trace
from helioloop_device.optics import absorption_table, transition_table


def test_diffusion_profiles_match_gaussian_integral():
    p = Profile("donors", ((0, 0), (1, 1e17)), "erf", center=0.5, sigma=0.05)
    q = replace(p, kind="erfc")
    # Include tails well below one unit in last place of the large asymptote.
    positions = np.array([0, 0.35, 0.5, 0.6, 0.9, 1])
    target = [
        quad(
            lambda t: exp(-0.5 * t * t) / sqrt(2 * pi),
            -np.inf,
            (x - 0.5) / 0.05,
            epsabs=1.0e-30,
            epsrel=1.0e-12,
        )[0]
        for x in positions
    ]
    np.testing.assert_allclose(p.at(positions) / 1.0e17, target, rtol=1.0e-12, atol=0.0)
    np.testing.assert_allclose(
        q.at(1 - positions), p.at(positions), rtol=1.0e-12, atol=0.0
    )
    np.testing.assert_allclose(p.at(positions) + q.at(positions), 1.0e17, rtol=1.0e-15)


def test_nonmonotone_composition_and_electrical_mesh(tmp_path):
    gap = Profile(
        "eg",
        ((0, 1.0), (1, 2.0)),
        "alloy",
        bowing=0.4,
        composition=((0, 0), (0.5, 1), (1, 0)),
    )
    dopant = Profile("donors", ((0, 0.0), (1, 1.0e16)), "erfc", 0.5, 0.2)
    layer = Layer("bowed alloy", 1.0, 0.0, profiles=(gap, dopant))
    p = Project("alloy", (layer,), cells_per_layer=4)
    p.save(tmp_path / "cell.json")
    restored = Project.load(tmp_path / "cell.json")
    assert restored == p
    d = Device(restored)
    # y = [0, 1/4, 3/4, 3/4, 1/4, 0], P = 1 + .6 y + .4 y^2.
    np.testing.assert_allclose(
        d.eg, [1.0, 1.175, 1.675, 1.675, 1.175, 1.0], rtol=1.0e-14
    )
    assert d.doping @ d.width == pytest.approx(0.5e12, rel=1.0e-14)
    assert replace(gap, composition=()).at(0.5) == pytest.approx(1.4)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"kind": "erfc", "sigma": 0.0},
        {"kind": "erf", "center": 2.0},
        {"kind": "alloy", "bowing": 4.0},
        {"kind": "linear", "bowing": 0.2},
        {"kind": "alloy", "composition": [[0, 0.5], [1, 1.1]]},
        {"kind": "alloy", "composition": [[0, 0.2], [0.8, 0.3], [0.6, 0.5], [1, 0.4]]},
    ],
)
def test_invalid_grading(kwargs):
    with pytest.raises(ValueError):
        Profile("eg", ((0, 1.0), (1, 1.0)), **kwargs)


def test_urbach_value_and_first_derivative():
    gap, coefficient, tail = 1.2, 1.0e4, 0.02
    join = 1.21
    step = 1.0e-7
    e = np.array([1.1, 1.12, join - step, join, join + step, 1.5])
    wl = (1.0e9 * h * c / elementary_charge) / e[::-1]
    alpha = np.asarray(absorption_table(wl, gap, coefficient, urbach_eV=tail))[::-1, 1]
    assert alpha[1] / alpha[0] == pytest.approx(np.e, rel=1.0e-12)
    assert alpha[3] == pytest.approx(coefficient / sqrt(120), rel=1.0e-12)
    assert alpha[-1] == pytest.approx(5000.0, rel=1.0e-12)
    np.testing.assert_allclose(np.diff(alpha[2:5]) / step, alpha[3] / tail, rtol=5.0e-6)


def test_superposed_absorption_and_photon_budget():
    wl = [400, 700, 900, 1100]
    first = {"gap_eV": 1.3, "coefficient_cm": 8.0e3, "urbach_eV": 0.025}
    second = {"gap_eV": 2.2, "coefficient_cm": 3.0e4, "exponent": 2.0}
    t = transition_table(wl, [first, second])
    p = Project(
        "two edges",
        (Layer("film", 0.7, 0.0, absorption_table=t),),
        spectrum=tuple((x, 2.0e16) for x in wl),
    )
    d = Device(p)
    t1, t2 = [
        np.exp(-7.0e-5 * np.asarray(absorption_table(wl, **s))[:, 1])
        for s in (first, second)
    ]
    np.testing.assert_allclose(trace(d).transmittance, t1 * t2, rtol=1.0e-13)
    assert d.generation @ d.width == pytest.approx(
        2.0e16 * sum(1 - t1 * t2), rel=1.0e-12
    )
    with pytest.raises(ValueError):
        transition_table(wl, [])
    with pytest.raises(ValueError):
        absorption_table(wl, 1.0, 1.0, urbach_eV=-1.0)
