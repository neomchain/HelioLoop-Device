"""Live, read-only numerical gates against archived third-party outputs."""

import json
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from helioloop_device import Device, Project, silicon
from validation.audit import LIMITS, check, jobs, limits_for


def test_reference_bytes():
    """Protect the published tables against line-ending conversion on checkout."""
    root = Path(__file__).resolve().parents[1] / "validation"
    records = json.loads((root / "sandia/sources.json").read_text("utf-8"))["records"]
    hashes = {
        root
        / "tandem/JV_Top_and_ bottom_subcell.csv": "41598b2ebc8f7f1b7c32ad722211ade9a085dc0fea75dea1e001fc8c6074d03b",
        root
        / "tandem/JV_tandem_interpolated.txt": "22c5002f5b42f006af8410a9276ff36df66806a2a53afdabee5075a994085dbc",
    }
    for record in records:
        hashes[root / "sandia" / Path(record["member"]).name] = record["sha256"]
    assert len(hashes) == 5
    for path, expected in hashes.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name


def test_nonuniform_face_coordinates_and_field_integral():
    """Contacts and discontinuities stay on physical cell boundaries."""
    fractions = ((0.0, 0.1, 0.7, 1.0), (0.0, 0.3, 0.5, 0.6, 1.0))
    d = Device(replace(silicon(), mesh_fractions=fractions))
    nodes, faces = d.profile(d.equilibrium())
    np.testing.assert_allclose(
        faces["x_um"],
        [0.0, 0.04, 0.28, 0.4, 1.6, 2.4, 2.8, 4.4],
        rtol=0,
        atol=1e-13,
    )
    # The electric field is averaged over the adjacent node-to-node interval.
    drop = nodes["potential_V"][0] - nodes["potential_V"][-1]
    assert faces["field_V_cm"] @ d.dx == pytest.approx(drop, abs=1e-13)


@pytest.mark.parametrize(
    "group,name,fn,args",
    [pytest.param(group, name, fn, args, id=name) for group, name, fn, args in jobs()],
)
def test_regression(group, name, fn, args):
    errors, _ = fn(*args)
    bounds = limits_for(group, name)
    failed = check(errors, bounds)
    assert not failed, {k: (errors.get(k), bounds[k]) for k in failed}
    if group == "scaps":
        # Keep both terminal orientations in the scientific report even while
        # some discrepancies exceed strict targets. No expected-failure skip.
        for key in LIMITS["scaps_targets"]:
            assert np.isfinite(errors[key]) and errors[key] >= 0
        check_face_profiles(name)


def check_face_profiles(name):
    """Short-circuit profiles in positive x, with a 5% relative RMS limit."""
    folder = Path(__file__).resolve().parents[1] / "validation/data" / name
    d = Device(Project.load(folder / "project.json"))
    _, faces = d.profile(d.solve())
    with np.load(folder / "native.npz") as reference:
        profile = reference["profile"]
        voltage, signed_current = reference["iv"][0]
    assert voltage == 0
    # The native profiles use the signed terminal convention for both
    # components (mA/cm²), opposite to the Python spatial convention.
    j = signed_current * 1e-3
    np.testing.assert_allclose(
        (profile[:, 8] + profile[:, 9]) * 1e-3, j, rtol=0, atol=1e-6
    )
    for column, key in enumerate(("field_V_cm", "Jn_A_cm2", "Jp_A_cm2"), start=7):
        ref = np.interp(faces["x_um"], profile[:, 0], profile[:, column])
        if column == 7:
            scale = np.max(abs(profile[:, column]))
        else:
            ref *= -1e-3
            scale = max(abs(j), 1e-6)
        relative = np.sqrt(np.mean((faces[key] - ref) ** 2)) / scale
        assert relative < 0.05, (key, relative)


def test_gate_rejects_missing_nonfinite_or_invalid_errors():
    values = {
        "nan": np.nan,
        "inf": np.inf,
        "negative": -1.0,
        "excess": 2.0,
        "boundary": 1.0,
    }
    assert check(values, dict.fromkeys([*values, "missing"], 1.0)) == [
        "nan",
        "inf",
        "negative",
        "excess",
        "missing",
    ]
