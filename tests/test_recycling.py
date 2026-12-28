"""Photon recycling: energy balance, limits and coupling to drift-diffusion."""

import numpy as np
import pytest

from helioloop_device import Device, Project
from helioloop_device.recycling import Optics, RecyclingDevice, reabsorption

WIDTHS = np.r_[np.linspace(2e-7, 3e-6, 12), np.linspace(3e-6, 2e-7, 12)]
ALPHA = np.array([50.0, 5e3, 3e4, 1.5e5])
WEIGHT = np.array([0.1, 0.4, 0.3, 0.2])


@pytest.mark.parametrize("front, back", [(0.0, 0.0), (0.0, 0.9), (1.0, 1.0), (0.3, 0.5)])
def test_every_emitted_photon_is_accounted_for(front, back):
    optics = Optics(front_reflectance=front, back_reflectance=back)
    matrix, out_front, out_back = reabsorption(WIDTHS, ALPHA, WEIGHT, optics)
    assert np.allclose(matrix.sum(axis=0) + out_front + out_back, 1, atol=1e-9)
    assert matrix.min() >= 0


def test_perfect_mirrors_reabsorb_everything_and_thin_films_little():
    perfect = Optics(front_reflectance=1.0, back_reflectance=1.0)
    assert np.allclose(reabsorption(WIDTHS, ALPHA, WEIGHT, perfect)[0].sum(axis=0), 1)
    thin = reabsorption(np.full(5, 2e-9), ALPHA, WEIGHT, Optics())[0]
    assert thin.sum(axis=0).max() < 0.1


def cell(radiative):
    def layer(name, width, doping, eg, chi, nt, **extra):
        tau = 1 / (1e-15 * 1e7 * nt)
        return dict(
            name=name, width_um=width, doping=doping, eg=eg, chi=chi, eps=10.0,
            nc=2e18, nv=1e19, mu_n=2.0, mu_p=2.0,
            traps=[dict(tau_n=tau, tau_p=tau, density=0.0, charge="neutral")],
            **extra,
        )

    return Project.from_dict(
        dict(
            schema=1, name="recycling", method="gummel", max_iterations=300,
            mesh_grading=1.6, spectrum=[[550.0, 1.3e17]],
            layers=[
                layer("ETL", 0.05, 1e18, 2.0, 3.9, 1e15),
                layer("absorber", 0.4, -1e16, 1.55, 3.9, 1e13,
                      alpha=1e5, radiative=radiative),
                layer("HTL", 0.05, -1e18, 2.1, 3.4, 1e15),
            ],
        )
    )


def test_recycling_raises_current_at_forward_bias_and_restores_the_device():
    device = Device(cell(1e-9))
    generation, radiative = device.generation.copy(), device.radiative.copy()
    plain = device.terminal(device.solve(0.9, 1.0, None))[1]
    recycled = RecyclingDevice(device, 1).solve(0.9, 1.0)[1][1]
    assert recycled < plain  # more delivered current (negative sign)
    assert np.array_equal(device.generation, generation)
    assert np.array_equal(device.radiative, radiative)


def test_no_radiative_recombination_means_no_change():
    device = Device(cell(0.0))
    plain = device.terminal(device.solve(0.5, 1.0, None))[1]
    recycled = RecyclingDevice(device, 1).solve(0.5, 1.0)[1][1]
    assert recycled == pytest.approx(plain, rel=1e-6)
