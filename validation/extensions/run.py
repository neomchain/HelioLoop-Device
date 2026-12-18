"""Additional analytical controls for the 0.3 transport extensions."""

import json
from pathlib import Path

import numpy as np
from scipy.constants import Boltzmann, elementary_charge as q, electron_mass, hbar
from scipy.linalg import expm
from scipy.special import dawsn

from helioloop_device import Barrier, Channel, Layer, Project, Trap, condition, photoionization

HERE = Path(__file__).resolve().parent
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))


def barriers():
    mass = 0.34
    scale = 1e-9 * np.sqrt(2 * mass * electron_mass * q) / hbar
    # Unequal, disconnected triangular peaks with different left and right slopes.
    path = Barrier("intraband", "n", mass, (
        (0, 0), (0.3, 0.23), (1.3, 0), (1.9, 0), (3.5, 0.38), (4.0, 0)
    ))
    energy = np.linspace(0, 0.4, 81)
    integral = sum(2 * width / (3 * height) * np.maximum(height - energy, 0)**1.5
                   for width, height in ((1.3, 0.23), (2.1, 0.38)))
    exact = np.exp(-2 * scale * integral)
    actual = np.array([path.transmission(e) for e in energy])
    thermal_errors = []
    for width in (0.4, 1.2, 3.0):
        u = 0.24
        film = Barrier("left_contact", "p", mass, ((0, u), (width, u)))
        for vt in (0.018, 0.026, 0.034):
            # Closed form including the tail above the rectangular barrier.
            a, c = np.sqrt(u / vt), scale * width * np.sqrt(vt)
            tunnel = np.exp(-2 * a * c)
            mean = tunnel + 2 * c * (tunnel * dawsn(a - c) + np.exp(-a*a) * dawsn(c))
            thermal_errors.append(abs(sum(film.components(vt)) / mean - 1))
    return dict(wkb_multiple_peak_relative=max(abs(actual / exact - 1)),
                wkb_maxwell_relative=max(thermal_errors))


def structural():
    # At equilibrium np/(Nc Nv) is spatially constant, even in a graded junction.
    layer = Layer("graded", 1.0, 1e14, eg=0.8, doping_end=-2e14, traps=())
    project = Project("conversion", (layer,), cells_per_layer=12, spectrum=())
    density = 1e13
    donor = Trap(density=density, charge="donor")
    acceptor = Trap(density=density, charge="acceptor")
    stages = [dict(seconds=0.8, steps=4, bias_V=0, light=0, temperature_K=t)
              for t in (275, 340, 300)]
    frozen, rows = condition(project, 0, donor, acceptor,
        [Channel(1e14, 0.035, electrons=1, holes=1)], [Channel(100., 0.12)], stages, 0.73)
    state = np.array([0.27, 0.73])
    rates, fractions = [], []
    for stage in stages:
        vt = Boltzmann * stage["temperature_K"] / q
        kf, kr = 1e14 * np.exp(-0.835 / vt), 100 * np.exp(-0.12 / vt)
        generator = np.array([[-kf, kr], [kf, -kr]])
        for time in np.linspace(0, stage["seconds"], stage["steps"] + 1):
            fractions.append((expm(time * generator) @ state)[1])
            rates.append((kf, kr))
        state = expm(stage["seconds"] * generator) @ state
    measured = np.c_[rows["forward_per_s"], rows["reverse_per_s"]]
    total = rows["donor_cm3"] + rows["acceptor_cm3"]
    final = np.array([t.density for t in frozen.layers[0].traps]) / density
    return dict(paired_arrhenius_rate_relative=np.max(abs(measured / rates - 1)),
                metastable_fraction_absolute=max(abs(rows["acceptor_fraction"] - fractions)),
                site_inventory_relative=max(max(abs(total / density - 1)), max(abs(final - state))))


def optical(offset):
    layer = Layer("film", 2., 0., eg=1.2, nc=1e18, nv=1e18, traps=())
    project = Project("subgap", (layer,), cells_per_layer=10, spectrum=())
    level = Trap(1e-6, 2e-6, offset, 1e13, "donor")
    # Photon energies near 0.31, 0.62 and 0.95 eV. Only one channel is
    # accessible in the middle bin, selected by the sign of the trap offset.
    flux = np.array([1e15, 3e15, 2e15])
    beam = np.c_[[4000., 2000., 1300.], flux, [2e-11]*3, [1e-11]*3]
    summary, tables = photoionization(project, 0, level, beam, light=0, tolerance=1e-11)
    data, nodes = tables["impurity"], tables["nodes"]
    f = data["occupation"]
    dx = 2e-5
    n_abs = f[:, None] * level.density * 2e-11 * np.array([0, offset > 0, 1])
    p_abs = (1 - f[:, None]) * level.density * 1e-11 * np.array([0, offset < 0, 1])
    # Split independently computed photon loss at cell faces by absorption ratios.
    tau = np.cumsum((n_abs + p_abs) * dx, axis=0)
    faces = np.vstack([flux, flux * np.exp(-tau)])
    losses = -np.diff(faces, axis=0)[:, 1:] / dx
    branches = [(losses * x[:, 1:] / (n_abs + p_abs)[:, 1:]).sum(axis=1)
                for x in (n_abs, p_abs)]
    actual = np.array([data[k + "_excitation_cm3_s"] for k in ("conduction", "valence")])
    transmitted = tables["probe"]["transmitted_cm2_s"]
    # Independent electron and hole capture minus thermal and optical emission.
    vt = Boltzmann * 300 / q
    n1, p1 = 1e18 * np.exp((np.array([offset, -offset]) - 0.6) / vt)
    n, p = (nodes[k + "_cm3"][1:-1] for k in ("n", "p"))
    rn = ((1 - f) * n - f * n1) / level.tau_n - branches[0]
    rp = (f * p - (1 - f) * p1) / level.tau_p - branches[1]
    rec = nodes["recombination_cm3_s"][1:-1]
    return dict(
        optical_spectral_transmission_absolute=max(abs((transmitted - faces[-1]) / flux)),
        optical_branch_relative=np.max(abs(actual / branches - 1)),
        optical_photon_balance_relative=abs(actual.sum() * dx - sum(flux - transmitted)) / sum(flux),
        optical_local_carrier_balance_relative=np.max(abs(np.array([rn, rp]) - rec) / actual.sum(axis=0)),
        current_spread_A_cm2=summary["max_current_spread_A_cm2"],
    )


def evaluate():
    errors = {}
    for result in (barriers(), structural(), optical(0.16), optical(-0.16)):
        for key, value in result.items():
            if not np.isfinite(value):
                raise ArithmeticError(key)
            errors[key] = max(errors.get(key, 0.), float(value))
    return errors


if __name__ == "__main__":
    errors = evaluate()
    print(json.dumps(errors, indent=2, allow_nan=False))
    if set(errors) != set(LIMITS) - {"scope"} or any(v > LIMITS[k] for k, v in errors.items()):
        raise SystemExit(1)
