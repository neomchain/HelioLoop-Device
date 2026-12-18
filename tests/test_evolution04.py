"""Independent continuum and momentum-space controls. See docs/Evolution.md."""

from itertools import pairwise

import numpy as np
from scipy.constants import Boltzmann, electron_mass, h
from scipy.constants import elementary_charge as q
from scipy.integrate import quad

from helioloop_device import Device, Layer, Project, simulate_transient


def diffusion_errors(cells, steps):
    temperature, mobility, width_um = 300.0, 12.0, 2.0
    diffusivity = mobility * Boltzmann * temperature / q
    tau = (width_um * 1e-4 / np.pi) ** 2 / diffusivity
    rate = 1e19
    layer = Layer(
        "slab", width_um, 0.0, mu_n=mobility, mu_p=mobility, traps=(), nc=1e19, nv=1e19
    )
    grid = np.linspace(0.0, 1.0, 2049)
    project = Project(
        "diffusion",
        (layer,),
        temperature=temperature,
        cells_per_layer=cells,
        generation_profile=tuple(zip(width_um * grid, rate * np.sin(np.pi * grid))),
    )
    profiles = []
    simulate_transient(
        project,
        [0, tau, 2 * tau],
        0.0,
        [1.0, 0.0, 0.0],
        electronic=True,
        snapshots=profiles,
        max_step_s=tau / steps,
    )
    ni = np.sqrt(layer.nc * layer.nv) * np.exp(
        -layer.eg * q / (2 * Boltzmann * temperature)
    )
    angles = np.linspace(0, np.pi, cells + 1)
    shape = -np.diff(np.cos(angles)) * cells / np.pi
    decay = np.exp(-1)
    amplitudes = [1.0, 1 - decay, (1 - decay) * decay]
    errors = []
    for profile, amplitude in zip(profiles, amplitudes, strict=True):
        excess = np.array([profile[k][1:-1] - ni for k in ("n_cm3", "p_cm3")])
        errors.append(np.max(abs(excess / (rate * tau) - amplitude * shape)))
    return np.array(errors)


def test_diffusion_spatial_convergence():
    errors = [diffusion_errors(n, 1)[0] for n in (8, 16, 32)]
    print("steady spatial errors", *errors)
    assert all(3.8 < a / b < 4.2 for a, b in pairwise(errors))
    assert errors[-1] < 0.001


def test_diffusion_ramp_and_decay():
    errors = np.array([diffusion_errors(64, m)[1:] for m in (4, 8, 16)])
    print("ramp and dark errors", errors)
    peak = errors.max(axis=1)
    assert all(1.7 < a / b < 2.3 for a, b in pairwise(peak))
    assert peak[-1] < 0.012


def incident_flux(mass, temperature, source, target, fermi):
    """One-way number flux in cm^-2 s^-1. Band energies in eV."""
    kt = Boltzmann * temperature
    scale = np.sqrt(2 * mass * kt)
    # Dimensionless momenta p/scale. Only normal kinetic energy clears the step.
    threshold = np.sqrt(max(0.0, (target - source) * q / kt))
    transverse = quad(
        lambda u: np.exp(-(u**2)), -np.inf, np.inf, epsrel=1e-12, epsabs=0
    )[0]
    normal = quad(
        lambda u: (scale * u / mass) * np.exp(-(u**2)),
        threshold,
        np.inf,
        epsrel=1e-12,
        epsabs=0,
    )[0]
    occupation = np.exp((fermi - source) * q / kt)
    return 2 * (scale / h) ** 3 * transverse**2 * normal * occupation / 1e4


def test_richardson_against_momentum_integrals():
    common = {"mu_n": 1e13, "mu_p": 1e13, "traps": ()}
    a = Layer("a", 0.4, 0.0, chi=4.12, eg=1.1, **common)
    b = Layer("b", 0.4, 0.0, chi=3.98, eg=1.32, nc=2e18, nv=5e18, **common)
    masses = (0.23, 0.71)
    errors = []
    for temperature in (270.0, 375.0):
        vt = Boltzmann * temperature / q
        for layers in ((a, b), (b, a)):
            project = Project(
                "step",
                layers,
                temperature=temperature,
                cells_per_layer=4,
                richardson_masses=(masses,),
            )
            device = Device(project)
            ref = layers[0].chi + layers[0].eg / 2
            # The common face lies midway between the two cell centres.
            potentials = (-0.013, 0.027)
            face = sum(potentials) / 2
            ec = [ref - layer.chi - face for layer in layers]
            holes = [layer.eg - edge for layer, edge in zip(layers, ec)]
            for sign in (-1, 1):
                y = np.zeros((10, 3))
                y[:5, 0], y[5:, 0] = potentials
                y[5:, 1:] = sign * np.array([0.019, -0.037])
                _, _, jn, jp, _ = device.fields((y / vt).ravel())
                for i, (band, current) in enumerate(((ec, jn[4]), (holes, jp[4]))):
                    charge = -q if i == 0 else q
                    mass = electron_mass * masses[i]
                    fr = y[5, i + 1] if i == 0 else -y[5, i + 1]
                    forward = incident_flux(mass, temperature, *band, 0.0)
                    reverse = incident_flux(mass, temperature, *band[::-1], fr)
                    expected = charge * (forward - reverse)
                    errors.append(abs(current / expected - 1))
    print("maximum relative flux error", np.max(errors))
    assert np.max(errors) < 1e-8
