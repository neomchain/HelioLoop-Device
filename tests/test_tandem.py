"""Series inversion and DD integration criteria, independent of expected efficiencies."""

from dataclasses import replace

import numpy as np
import pytest

from helioloop_device import Device
from helioloop_device.analysis import metrics
from helioloop_device.optics import trace
from helioloop_device.tandem import perovskite_silicon, series_curve, simulate_tandem


def test_affine_series_exact_including_interconnect():
    # Three affine branches V=Voc+r*J with staggered breakpoints.
    curves = []
    for i, (voc, r) in enumerate(((1.0, 40.0), (0.6, 50.0), (0.4, 30.0))):
        j = np.linspace(-0.03, 0.001, 21 + i)
        curves.append(np.c_[voc + r * j, j])
    c = series_curve(curves, interconnect=5.0)
    np.testing.assert_allclose(c[:, 0], 2.0 + 125 * c[:, 1], atol=1e-14)
    m = metrics(c, 0.1)
    assert m["Voc_V"] == pytest.approx(2.0, abs=1e-13)
    assert m["Jsc_A_cm2"] == pytest.approx(2.0 / 125, abs=1e-13)
    assert m["Pmp_W_cm2"] == pytest.approx(1.0 / 125, abs=1e-13)
    assert m["FF"] == pytest.approx(0.25, abs=1e-13)


def test_reject_uncovered_and_nonmonotone():
    c = np.array([[0.0, -1.0], [1.0, 0.0], [2.0, 1.0]])
    with pytest.raises(ValueError, match="short"):
        series_curve([c, c + [0.0, 0.1]])
    with pytest.raises(ValueError, match="increasing"):
        series_curve([c, c[::-1]])
    with pytest.raises(ValueError):
        simulate_tandem(perovskite_silicon(), terminals=3)
    top, bottom = perovskite_silicon()
    with pytest.raises(ValueError, match="front"):
        simulate_tandem([replace(top, rear_illumination=True), bottom])


def test_coupled_dd_tandem():
    top, bottom = perovskite_silicon()
    wl = [550.0, 950.0, 1300.0]
    series = simulate_tandem(
        [top, bottom], points=35, wavelengths=wl, interconnect=0.25
    )
    independent = simulate_tandem([top, bottom], terminals=4, points=35)
    assert independent.curve is None
    assert (
        0
        < series.metrics["Pmp_W_cm2"]
        <= independent.metrics["Pmp_W_cm2"]
        < series.incident
    )
    assert independent.metrics["Pmp_W_cm2"] == pytest.approx(
        sum(m["Pmp_W_cm2"] for m in series.submetrics), rel=1e-10
    )
    assert series.max_current_spread_A_cm2 < 1e-7
    assert series.metrics["Voc_V"] == pytest.approx(
        sum(m["Voc_V"] for m in series.submetrics), abs=1e-10
    )
    v, j = series.curve.T
    assert v[0] <= 0 and v[-1] > 0
    np.testing.assert_allclose(
        v,
        sum(np.interp(j, c[:, 1], c[:, 0]) for c in series.subcells) + 0.25 * j,
        atol=1e-12,
    )
    assert 0 < series.eqe[0][0] < 1 and series.eqe[0][1] == 0
    assert 0 < series.eqe[1][1] < 1 and series.eqe[1][2] == 0
    assert series.eqe[1][0] <= trace(Device(top), [(550.0, 1.0)]).transmittance[0]
