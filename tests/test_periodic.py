"""Periodic drive regression. The archived four-cycle miss is intentional."""

import json
from pathlib import Path

import numpy as np
import pytest

from validation.periodic import run as periodic


def saved(name):
    return json.loads(
        Path(periodic.__file__).with_name(name + "_cycles.json").read_text()
    )


def test_lock_in_sign_phase_and_cycle_boundaries():
    # Two cycles after an unrelated sample. A sinusoidal voltage and its
    # derivative must give a positive imaginary admittance.
    n = 24
    phi = 2 * np.pi * np.arange(1, 2 * n + 1) / n
    v = periodic.harmonics(np.r_[13, 2 + np.sin(phi)], n, 2)
    i = periodic.harmonics(np.r_[7, 5 + 3 * np.sin(phi) + 4 * np.cos(phi)], n, 2)
    np.testing.assert_allclose(v, -1j, atol=1e-14, rtol=0)
    np.testing.assert_allclose(i / v, 3 + 4j, atol=1e-14, rtol=0)


def test_recorded_outcome_and_protocol():
    short, long = saved("four"), saved("six")
    assert (
        periodic.failures(short)
        == short["failures"]
        == ["mixed 0.32 Hz: last_cycles_state_relative"]
    )
    assert periodic.failures(long) == long["failures"] == []
    for row in short["cases"] + long["cases"]:
        mixed = row["case"] == "mixed"
        y, _, _ = periodic.target(periodic.fixture(mixed), row["frequency_Hz"], mixed)
        values = {k: complex(*z) for k, z in row["Y_S_cm2"].items()}
        assert values["AC"] == pytest.approx(y, rel=1e-8, abs=0)
        extrapolated = 2 * values["fine"] - values["coarse"]
        assert values["extrapolated"] == extrapolated
        errors = row["errors"]
        assert errors["extrapolated_Y_relative"] == pytest.approx(
            abs(extrapolated / y - 1), abs=1e-8
        )
        assert errors["extrapolated_phase_deg"] == pytest.approx(
            abs(np.angle(extrapolated / y, deg=True)), abs=1e-6
        )
        assert errors["amplitude_Y_relative"] == pytest.approx(
            abs(values["half_amplitude_coarse"] / values["coarse"] - 1), abs=1e-12
        )
    del long["cases"][0]["errors"]["inventory_relative"]
    long["cases"][0]["errors"]["face_spread_over_signal"] = np.nan
    assert len(periodic.failures(long)) == 2


@pytest.mark.parametrize("index", [0, 1, 2])
def test_live_coarse_drive(index):
    # Replay one resolution per case here. The CLI runs every history,
    # amplitude and grid, including the six-cycle follow-up.
    row = saved("four")["cases"][index]
    mixed = row["case"] == "mixed"
    p = periodic.PROTOCOL
    measured = periodic.measure(
        periodic.fixture(mixed),
        row["frequency_Hz"],
        mixed,
        p["coarse_steps"],
        p["amplitude_V"],
        p["cycles"],
    )
    np.testing.assert_allclose(
        measured["y"][-1], complex(*row["Y_S_cm2"]["coarse"]), rtol=1e-7, atol=0
    )
    bounds = periodic.CRITERIA["maximum"]
    assert measured["inventory"] <= bounds["inventory_relative"]
    assert measured["spread"] <= bounds["face_spread_over_signal"]
    state = measured["state"]
    settled = (
        periodic.relative(state[-2], state[-1]) <= bounds["last_cycles_state_relative"]
    )
    assert bool(settled) == (index != 1)
