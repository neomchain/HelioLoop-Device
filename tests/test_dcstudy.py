"""Regression of the separately assembled collocation and frozen grid audit."""

import json
from dataclasses import replace

import numpy as np
import pytest

from helioloop_device import Device, Project
from validation.audit import CASES, LIMITS, check, limits_for
from validation.dcstudy.check import HERE, PLAN, compare, report
from validation.dcstudy.collocation import solve
from validation.dcstudy.grid import conservation, short_circuit


def load(name):
    return json.loads((HERE / name).read_text(encoding="utf8"))


def test_live_collocation_and_finite_volume():
    folder = HERE.parent / "data" / "silicon"
    p = replace(Project.load(folder / "project.json"), cells_per_layer=320)
    with np.load(folder / "native.npz") as archive:
        voltage = archive["iv"][-1, 0]
        profile = archive["profile"]
    points = solve(
        p,
        voltage,
        PLAN["collocation_residual"][0],
        PLAN["collocation_voltage_step_V"],
        PLAN["max_nodes"],
    )
    assert [pt["voltage_V"] for pt in points] == [0, voltage]
    assert all(
        pt["minimum_cm3"] > 0 and pt["spread_A_cm2"] <= PLAN["max_current_spread_A_cm2"]
        for pt in points
    )
    d = Device(p)
    short = d.solve()
    high = d.solve(voltage, previous=short)
    currents = [d.terminal(s)[1] for s in (short, high)]
    assert compare(currents, [r["current_A_cm2"] for r in points])["pass"]
    assert not check(conservation(d, [short, high]), LIMITS["stress"])
    for key, value in short_circuit(d, short, profile).items():
        assert 0 <= value <= LIMITS["scaps"][key]


def test_collocation_enforces_scope():
    p = Project.load(HERE.parent / "data" / "silicon" / "project.json")
    for varied in (
        replace(p, left_contact=(None, None)),
        replace(p, series=1),
        replace(p, rear_illumination=True),
    ):
        with pytest.raises(ValueError, match="homojunction"):
            solve(varied, 0.1, 1e-4, 0.025, 4000)


def test_grid_contains_all_controls_and_keeps_original_limits():
    grid = load("grid.json")
    reports = report()
    assert set(grid) == set(reports) == set(CASES)
    assert PLAN["cells_per_layer"] == [40, 80, 160, 320]
    assert PLAN["conventions"] == ["si", "legacy-25.9mV"]
    assert LIMITS["scaps_targets"]["max_current_over_peak"] == 0.01
    for name in CASES:
        case = reports[name]
        assert not case["all_pass"]
        for mode in PLAN["conventions"]:
            for row in grid[name][mode]:
                errors = row["errors"]
                assert set(limits_for("scaps", name)) | set(
                    LIMITS["scaps_targets"]
                ) <= set(errors) | set(row["ac_eqe_errors"])
                assert not check(errors, LIMITS["stress"])
                assert row["dc_pass"] == (mode == "legacy-25.9mV")
                assert ("max_current_over_peak" in row["target_failures"]) == (
                    mode == "si"
                )
                assert "native_Cf_nF_cm2" in row["target_failures"]
            assert case[mode]["mesh"][-1]["pass"]
            assert case[mode]["comparisons"][-1]["fine_vs_collocation"]["pass"]


def test_repeats_preserve_first_perovskite_miss():
    data = load("reference.json")
    for name in CASES:
        for mode in PLAN["conventions"]:
            records = data[name][mode]
            assert all(r["spread_pass"] for r in records)
            assert records[1]["repeat"]["pass"] == (name != "perovskite")
            assert records[-1]["repeat"]["pass"]


def test_mesh_limits_fail_closed_at_each_probe():
    assert compare([0, 0, 1], [0, 0, 1], 1)["pass"]
    for current in ([2e-5, 0, 1], [0, 2e-5, 1], [0, 0, 1.001]):
        assert not compare(current, [0, 0, 1], 1)["pass"]
