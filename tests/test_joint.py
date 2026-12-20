"""Full-device checks for combined charged capture and interfacial transfer."""

import json
from dataclasses import replace

import numpy as np
import pytest

from helioloop_device import ConvergenceError, Device, Project
from validation.joint import precision
from validation.joint.run import HERE, LIMITS, limits, point, project, signals


def test_raw_and_refined_studies_are_separate():
    initial = json.loads((HERE / "results.json").read_text(encoding="utf8"))
    fine = json.loads((HERE / "fine_results.json").read_text(encoding="utf8"))
    assert not initial["tests"]["ratio"] and not initial["tests"]["step"]
    assert fine["tests"]["ratio"] and fine["tests"]["step"]
    assert not fine["tests"]["three_locations"] and fine["tests"]["interface"]
    runs = json.loads((HERE / "precision_results.json").read_text(encoding="utf8"))
    assert list(map(int, runs)) == precision.RULES["meshes"]
    assert all(row["passed"] for run in runs.values() for row in run)
    for key, rows in runs.items():
        for raw, row in zip(fine["meshes"][key]["slopes"], rows, strict=True):
            assert raw["step_V"] == row["step_V"]
            assert row["slopes"]["raw_A_cm2"]["max_relative"] == pytest.approx(
                raw["max_relative"], abs=1e-10
            )
            assert (
                row["slopes"]["linearized_A_cm2"]["max_relative"]
                <= LIMITS["DC_derivative_relative"]
            )


def test_device_roundtrip_and_joint_symmetry(tmp_path):
    p = project(10)
    path = tmp_path / "joint.json"
    p.save(path)
    assert Project.load(path) == p
    report, _ = point(p)
    for key in (
        "reflection",
        "terminals",
        "charge",
        "continuity",
        "dark",
        "occupation",
    ):
        assert report["tests"][key]
    assert report["loss_cm2_s"] > 0
    assert all(test["passed"] for test in limits(p).values())


def test_device_numerical_precision_and_state_ownership():
    p = project(40)
    d, s, _, y, _ = signals(p)
    before = s.variables.copy()
    sample = precision.sample(d, s, y[0], 0.0005)
    assert sample["passed"]
    np.testing.assert_array_equal(s.variables, before)
    with pytest.raises(ValueError, match="another device"):
        Device(p).current_precision(s)
    with pytest.raises(ConvergenceError):
        d.current_precision(replace(s, internal_v=0.3))


def test_reject_effective_neutral_speeds_and_out_of_gap():
    p = project(10)
    (trap,) = p.interface_traps
    with pytest.raises(ValueError, match="charged sheet"):
        replace(p, interface_traps=(replace(trap, density=0, charge="neutral"),))
    with pytest.raises(ValueError, match="common gap"):
        Device(replace(p, interface_traps=(replace(trap, above_ev=2.0),)))
