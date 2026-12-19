"""Input, thermal, grading, optical and structural checks for capture profiles."""

from dataclasses import replace

import numpy as np
import pytest

from helioloop_device import Device, Layer, Project, Trap, condition, photoionization
from helioloop_device.model import MultiTrap, Profile, Transition, split_density_profile

TABLE = ((-0.15, 2e-15, 1e-15), (0.15, 2e-15, 1e-15))
V = (1.5e7, 1.0e7)
SCALE = ((0, 0), (0.234, 2.5), (0.705, 0), (1, 1.2))
T = Trap(
    density=3e13,
    charge="donor",
    capture_table=TABLE,
    thermal_velocities=V,
    density_profile=SCALE,
)


@pytest.mark.parametrize(
    "bad",
    [
        {"capture_table": None},
        {"thermal_velocities": ()},
        {"thermal_velocities": (0, 1)},
        {"thermal_velocities": (True, 1)},
        {"thermal_velocities": (1, np.nan)},
        {"capture_table": TABLE[:1]},
        {"capture_table": TABLE[::-1]},
        {"capture_table": ((0, 1, 1), (0.1, 1, -1))},
        {"capture_table": ((0, 1), (1, 1))},
        {"capture_table": ((0, 1, 1), (1, 1, np.inf))},
        {"capture_table": ()},
        {"charge": "neutral", "density": 0},
        {"distribution": "gaussian", "width_ev": 0.04},
        {"offset_ev": 0.151},
        {"density_profile": ((0.1, 1), (1, 1))},
        {"density_profile": ((0, 0), (1, -1))},
        {"density_profile": ((0, 0), (0.1, 1), (0.1, 0), (1, 0))},
    ],
)
def test_invalid_capture_inputs(bad):
    with pytest.raises(ValueError):
        replace(T, **bad)


@pytest.mark.parametrize(
    "level",
    [
        replace(
            T,
            distribution="uniform",
            width_ev=0.55,
            bins=2,
            capture_table=((-1, 1e-15, 1e-15), (1, 1e-15, 1e-15)),
        ),
        replace(
            T, offset_ev=0.5, capture_table=((-1, 1e-15, 1e-15), (1, 1e-15, 1e-15))
        ),
    ],
)
def test_full_support_must_fit_local_gap(level):
    with pytest.raises(ValueError, match="outside the gap"):
        Device(
            Project(
                "tail",
                (Layer("film", 1, 0, nc=1e18, nv=1e18, eg=0.96, traps=(level,)),),
            )
        )


def test_constant_table_temperature_and_serialization(tmp_path):
    multi = MultiTrap(5e12, 1, (Transition(0, 2e-8, 1e-8),), SCALE)
    group = replace(T, distribution="tail_up", width_ev=0.02)
    layer = Layer(
        "graded",
        1.2,
        0,
        traps=(T, group),
        multivalent=(multi,),
        profiles=(Profile("trap_scale", ((0, 1.0), (1, 1.5))),),
    )
    p = Project(
        "temperature",
        (layer,),
        temperature=360.0,
        reference_temperature=300.0,
        mesh_fractions=((0, 0.1, 0.27, 0.68, 1.0),),
    )
    path = tmp_path / "project.json"
    p.save(path)
    assert Project.load(path) == p
    d = Device(p)
    for (_, t), (_, w) in zip(d.traps, d.trap_groups):
        assert t.tau_n == pytest.approx(
            1 / (w * T.density * 2e-15 * V[0] * np.sqrt(1.2)), rel=1e-13
        )
        assert t.tau_p == pytest.approx(
            1 / (w * T.density * 1e-15 * V[1] * np.sqrt(1.2)), rel=1e-13
        )
    actual, _ = d.profile(d.equilibrium())
    x, y = np.array(SCALE).T
    area = np.dot(np.diff(x), (y[1:] + y[:-1]) / 2)
    for key, density in [
        ("trap_1", T.density),
        ("trap_2", T.density),
        ("center_1", multi.density),
    ]:
        local = actual[key + "_density_cm3"] / density / d.trap_scale
        assert local @ d.width == pytest.approx(area * 1.2e-4, rel=1e-13)
        np.testing.assert_allclose(local[[0, -1]], [0, 1.2], rtol=1e-13)
    legacy = tuple(
        Trap(
            1 / (T.density * 2e-15 * V[0]),
            1 / (T.density * 1e-15 * V[1]),
            density=T.density,
            charge="donor",
            distribution=t.distribution,
            width_ev=t.width_ev,
            density_profile=SCALE,
        )
        for t in (T, group)
    )
    d0 = Device(replace(p, layers=(replace(layer, traps=legacy),)))
    y0 = np.tile([0.05, 0.1, -0.3], d.count)
    np.testing.assert_allclose(d.fields(y0)[-1], d0.fields(y0)[-1], rtol=2e-14)


def test_profile_restriction_and_beam():
    left, right = split_density_profile(SCALE)
    for i, part in enumerate((left, right)):
        x = np.linspace(0, 1, 101)
        np.testing.assert_allclose(
            np.interp(x, *zip(*part)), np.interp((i + x) / 2, *zip(*SCALE)), atol=2e-15
        )
    p = Project("probe", (Layer("film", 2, 0, traps=()),), cells_per_layer=6)
    info, tables = photoionization(p, 0, T, [[1500, 1e16, 1e-13, 1e-13]], light=0)
    area = 0.705 * 2.5 / 2 + (1 - 0.705) * 1.2 / 2
    assert tables["probe"]["transmitted_cm2_s"][0] / 1e16 == pytest.approx(
        np.exp(-area * 2e-4 * T.density * 1e-13), rel=2e-14
    )
    assert info["photon_balance_relative"] < 1e-12
    stages = [dict(seconds=1.0, steps=2, bias_V=0.0, light=0.0)]
    channels = [dict(attempt_s=1.0, activation_eV=0.0)]
    b = replace(T, charge="acceptor")
    with pytest.raises(ValueError, match="density profile"):
        condition(p, 0, T, replace(b, density_profile=()), channels, [], stages)
    frozen, hist = condition(p, 0, T, b, channels, [], stages)
    assert hist["acceptor_fraction"][-1] == pytest.approx(1 - np.exp(-1))
    assert sum(t.density for t in frozen.layers[0].traps) == pytest.approx(T.density)
    for t in frozen.layers[0].traps:
        assert t.tau_n * t.density == pytest.approx(T.tau_n * T.density)
