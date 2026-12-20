"""Fixed control failures remain failures even when their cause is identified."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from validation.ionstudy import reference, run


def saved():
    return json.loads((run.HERE / "results.json").read_text(encoding="utf8"))


def test_blocking_limits_and_mesh_orders():
    y, x = reference.insulating([1e-9, 1e9])
    cap = y / (2j * np.pi * np.array([1e-9, 1e9]))
    z = reference.L / (2 * reference.DEBYE)
    np.testing.assert_allclose(
        cap,
        reference.EPS / reference.L * np.array([z / np.tanh(z), 1]),
        rtol=1e-8,
        atol=0,
    )
    assert np.all(y.real > 0) and np.all(x.real < 0) and np.all(x.imag > 0)
    actual = run.blocking()
    records = saved()["blocking"]
    for row, archived in zip(actual["grids"], records["grids"], strict=True):
        for key in ("Y_S_cm2", "centroid_um_per_V"):
            np.testing.assert_allclose(row[key], archived[key], rtol=1e-6, atol=0)
    assert min(actual["minimum_order"].values()) >= run.LIMITS["blocking"]["min_order"]


def test_continuous_integral_uses_displacement_at_cycle_boundary():
    # Independently integrate a scalar relaxation with a nonzero initial
    # derivative and unequal charge at the two ends of the first cycle.
    slab = reference.Slab.__new__(reference.Slab)
    slab.a = np.array([[-0.7]])
    slab.b = np.array([1.0])
    slab.c = np.array([[2.0], [3.0], [-1.0]])
    slab.d = np.array([0.1, 0.2, 0])
    omega = 2 * np.pi

    def responses(t):
        v = np.sin(omega * t)
        dv = omega * np.cos(omega * t)
        state = ((np.exp(1j * omega * t) - np.exp(-0.7 * t)) / (0.7 + 1j * omega)).imag
        current = 2 * state + 0.1 * v + 3 * (v - 0.7 * state) + 0.2 * dv
        return current, -state

    def integrate(k, column):
        return sum(
            factor
            * quad(
                lambda t, wave=wave: responses(t)[column] * wave(omega * t), k, k + 1
            )[0]
            for wave, factor in ((np.sin, 2), (np.cos, 2j))
        )

    expected = [[integrate(k, i) for i in (0, 1)] for k in (0, 1)]
    np.testing.assert_allclose(slab.continuous(1, 2), expected, rtol=1e-12, atol=1e-14)


def test_live_mixed_operator_and_exact_time_grid():
    report = saved()
    observed = run.mixed()
    for row, archived in zip(observed["grids"], report["mixed"]["grids"], strict=True):
        for key in ("Y_S_cm2", "centroid_um_per_V"):
            np.testing.assert_allclose(row[key], archived[key], rtol=1e-7, atol=0)
    report["mixed"] = observed
    report["blocking"] = run.blocking()
    report["continuous"] = [run.continuous(m) for m in run.CONTINUOUS["cells"]]
    assert run.failures(report) == report["failures"]


def test_original_evidence_and_sharper_mesh_remain_unsettled():
    report = saved()
    original = json.loads(
        (Path(run.periodic.__file__).parent / "four_cycles.json").read_text()
    )
    assert run.periodic.failures(original) == [
        "mixed 0.32 Hz: last_cycles_state_relative"
    ]
    expected = [
        f"settling {m} cells {n} steps cycle 4 last_cycles_state_relative"
        for m in (6, 12)
        for n in (24, 48)
    ] + [f"continuous {m} cells cycle 4 last_cycles_state_relative" for m in (6, 12)]
    assert run.failures(report) == report["failures"] == expected
    coarse = report["settling"][0]["runs"][0]
    assert coarse["last_cycles_state_relative"][2] == pytest.approx(
        original["cases"][1]["errors"]["last_cycles_state_relative"], rel=1e-6
    )
    for row in report["settling"]:
        for rec in row["runs"]:
            xy = np.asarray(rec["nonlinear_centroid_um_per_V"])
            centroid = xy[:, 0] + 1j * xy[:, 1]
            increment = np.diff(centroid)
            np.testing.assert_allclose(
                abs(increment / centroid[1:]),
                rec["last_cycles_state_relative"],
                rtol=1e-7,
                atol=0,
            )
            measured = increment[-1] / increment[-2]
            assert (
                abs(measured / rec["predicted_cycle_decay"] - 1)
                < run.LIMITS["settling"]["max_relative_centroid_decay_error"]
            )
    report["continuous"][0]["last_cycles_Y_relative"][-1] = np.nan
    report["mixed"]["grids"][0]["oscillating_inventory_per_V"] = 1.0
    assert len(run.failures(report)) == len(expected) + 2


def test_live_nonlinear_six_cycle_decay_on_refined_mesh():
    report = saved()
    run_record, _ = run.trace(12, 24)
    prior = report["settling"][1]["runs"][0]
    for key in ("nonlinear_Y_S_cm2", "nonlinear_centroid_um_per_V"):
        np.testing.assert_allclose(run_record[key], prior[key], rtol=1e-7, atol=0)
    report["settling"][1]["runs"][0] = run_record
    assert run.failures(report) == report["failures"]
