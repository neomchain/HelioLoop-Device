"""Portable regression for the JSON interface used by HelioLoop research agents."""

import json

import numpy as np
import pytest

from helioloop_device import simulate
from helioloop_device.engine import HC
from validation.agent_compat import METRIC_RTOL, silicon_request


def test_legacy_request_on_wire():
    request = silicon_request()
    encoded = json.dumps(request, allow_nan=False, sort_keys=True)
    output = simulate(**request)
    assert json.dumps(request, allow_nan=False, sort_keys=True) == encoded
    result = json.loads(json.dumps(output, allow_nan=False))
    assert set(result) == {
        "terminal_voltage_V",
        "current_density_A_cm2",
        "incident_W_cm2",
        "max_current_spread_A_cm2",
        "metrics",
    }
    # The terminal and internal voltages differ by Rs * J, including the shunt.
    v, j = (
        np.asarray(result["terminal_voltage_V"]),
        np.asarray(result["current_density_A_cm2"]),
    )
    assert len(v) == len(j) == len(request["internal_voltages"])
    np.testing.assert_allclose(
        v - 0.45 * j, request["internal_voltages"], atol=1e-14, rtol=0
    )
    assert result["incident_W_cm2"] == pytest.approx(
        0.75 * 3.2e17 * HC / 650, rel=1e-12
    )
    assert result["max_current_spread_A_cm2"] < 1e-7
    # Parent pvagent.device_simulator.simulate at b4a7765, identical wire request.
    assert result["metrics"] == pytest.approx(
        {
            "Jsc_A_cm2": 0.02731263195495321,
            "Voc_V": 0.5034442326569313,
            "Vmp_V": 0.4186665638979555,
            "Jmp_delivered_A_cm2": 0.025185413560099193,
            "Pmp_W_cm2": 0.010544290555555703,
            "FF": 0.7668359099740889,
            "PCE_percent": 14.376155023399837,
        },
        rel=METRIC_RTOL,
        abs=0,
    )


def test_restricted_sweep_and_dark_emit_diagnostics():
    p = silicon_request()["project"]
    dark = simulate(p, [0.0, 0.1, 0.2], 0.0)
    assert dark["incident_W_cm2"] == 0
    assert dark["current_density_A_cm2"][0] == pytest.approx(0.0, abs=1e-14)
    # A valid curve without a positive open-circuit intersection must remain usable.
    short = simulate(p, [-0.02, 0.0, 0.1], 0.75, [1e-3, 0.2])
    for output in (dark, short):
        assert "metrics" not in output
        assert output["operating_points_unavailable"]
        assert len(output["current_density_A_cm2"]) == 3
        json.dumps(output, allow_nan=False)


def test_reject_invalid_protocol():
    project = silicon_request()["project"]
    with pytest.raises(ValueError, match="schema"):
        simulate(dict(project, schema=999), [0.0])
    with pytest.raises(ValueError, match="light"):
        simulate(project, [0.0], light_ramp=[-0.1])
    with pytest.raises(ValueError, match="bias"):
        simulate(project, [])
