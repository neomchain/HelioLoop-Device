from dataclasses import replace
import json
import numpy as np
import pytest
from helioloop_device import Device, sweep, silicon, simulate
from helioloop_device.engine import Q, EPS, HC
from helioloop_device.measurements import (
    radiative_limit,
    admittance_scan,
    spectral_response,
    mott_schottky,
)
from helioloop_device.research import (
    Queue,
    combinations,
    scan,
    optimize_power,
    fit_jv,
    energy_yield,
)

P = replace(silicon(), cells_per_layer=8)
V = np.linspace(-0.08, 0.62, 15)
AXES = {"series": [0.0, 1.0], "shunt_conductance": [0.0001, 0.0005]}


def test_mott_schottky_analytical():
    v = np.linspace(-0.5, 0.2, 15)
    c = np.sqrt(11.7 * EPS * Q * 1e16 / (2 * (0.7 - v)))
    ms = mott_schottky(v, c, 11.7)
    np.testing.assert_allclose(ms["apparent_cm3"], 1e16, rtol=1e-12)
    assert np.isnan(mott_schottky(v, c[::-1], 11.7)["apparent_cm3"]).all()
    with pytest.raises(ValueError):
        mott_schottky([0, 0, 1], [1, 1, 1], 10)


def test_ac_scan_and_spectral_response():
    ac = admittance_scan(P, [-0.1, 0], [1e3, 1e5])
    assert len(ac["G_S_cm2"]) == 4
    np.testing.assert_allclose(
        ac["B_S_cm2"], 2 * np.pi * ac["frequency_Hz"] * ac["C_F_cm2"]
    )
    response = spectral_response(P, [600, 1500], 0.1, 0.02)
    assert response["EQE"][1] == 0
    assert (
        0
        < response["responsivity_A_W"][0]
        == pytest.approx(response["EQE"][0] * Q * 600 / HC)
    )


def test_sq_limit_and_energy():
    table = radiative_limit(np.linspace(0.8, 2, 121))
    peak = np.argmax(table["PCE_percent"])
    assert 33.2 < table["PCE_percent"][peak] < 34
    assert 1.30 < table["gap_eV"][peak] < 1.38
    assert np.all((table["PCE_percent"] >= 0) & (table["PCE_percent"] < 100))
    assert np.all(table["Voc_V"] < table["gap_eV"])
    assert radiative_limit([2.5], ((650, 1.0e17),))["Pmp_W_cm2"][0] == 0


def test_agent_and_grid():
    assert len(list(combinations(AXES))) == 4
    assert len(list(combinations(AXES, "paired"))) == 2
    assert list(combinations(AXES, "uniform", seed=3)) == list(
        combinations(AXES, "uniform", seed=3)
    )
    with pytest.raises(ValueError):
        list(combinations({"a": [1], "b": [0, 1]}, "paired"))
    m = simulate(P.to_dict(), V.tolist(), light_ramp=[1e-5])
    assert m["max_current_spread_A_cm2"] < 1e-7
    json.dumps(m, allow_nan=False)
    rows = list(scan(P, V, AXES))
    assert len(rows) == 4
    expected = sweep(Device(replace(P, series=1, shunt_conductance=0.0005)), V)[0]
    np.testing.assert_allclose(rows[-1]["curve"], expected, atol=1e-11)


def test_fit_and_optimization():
    p = replace(P, series=0.43, shunt_conductance=0.00038)
    measured = sweep(Device(p), V)[0][1:-1]
    fit = fit_jv(P, V, AXES, measured)
    assert fit["converged"] and fit["rmse_A_cm2"] < 1e-8
    assert fit["parameters"]["series"] == pytest.approx(0.43, abs=1e-5)
    assert fit["parameters"]["shunt_conductance"] == pytest.approx(0.00038, abs=1e-7)
    with pytest.raises(ValueError, match="range"):
        fit_jv(P, V, AXES, [[0.1, 0], [0.2, 1], [2, 0]])
    optimum = optimize_power(P, V, AXES)
    assert optimum["converged"] and optimum["parameters"]["series"] < 1e-5


def test_yield_and_restart(tmp_path):
    intervals = [dict(hours=2, light=1), dict(hours=6, light=0)]
    rows = energy_yield(P, V, intervals)
    assert rows[-1]["cumulative_kWh_m2"] == pytest.approx(rows[0]["Pmp_W_cm2"] * 20)
    db = tmp_path / "measurements.sqlite"
    q = Queue(db)
    q.submit(P, dict(kind="wrong"))
    q.submit(P, dict(kind="yield", biases=V.tolist(), intervals=intervals))
    assert q.run_next() == (1, "failed")
    assert Queue(db).run_next() == (2, "done")
    assert q.run_next() is None
    assert list(q.records())[1]["result"]["summary"] == rows[-1]
