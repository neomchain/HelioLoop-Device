"""Shared subgap beam and carrier budget checks, independent of Device internals."""

import itertools
import json
from pathlib import Path

import numpy as np
from scipy.constants import Boltzmann, c, h
from scipy.constants import elementary_charge as Q
from scipy.integrate import quad, solve_ivp

from helioloop_device import Layer, Profile, Project, Trap, photoionization

HERE = Path(__file__).resolve().parent
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))
EDGES = np.array([0, 0.05, 0.15, 0.21, 0.37, 0.51, 0.66, 0.81, 0.87, 0.95, 1])
MID = (EDGES[1:] + EDGES[:-1]) / 2
LENGTH = 1.2e-4
WIDTH = LENGTH * np.diff(EDGES)
VT = Boltzmann * 300 / Q
A = Trap(
    2e-6,
    4e-6,
    0.065,
    2e13,
    "donor",
    density_profile=((0, 0.5), (0.16, 2.5), (0.19, 0.4), (1, 1.6)),
)
B = Trap(
    1e-6,
    3e-6,
    -0.085,
    1.5e13,
    "acceptor",
    density_profile=((0, 1.6), (0.57, 0.0), (0.7, 0.0), (1, 1.0)),
)


def project():
    layer = Layer(
        "probe",
        1.2,
        0,
        nc=1e18,
        nv=1e18,
        mu_n=4,
        mu_p=2,
        traps=(),
        profiles=(Profile("eg", ((0, 0.95), (1, 1.15))),),
    )
    return Project(
        "shared beam", (layer,), mesh_fractions=(tuple(EDGES),), tolerance=1e-11
    )


def experiment(levels, energy, flux, cross):
    beam = np.column_stack((h * c * 1e9 / (Q * energy), flux, cross))
    return photoionization(
        project(), 0, levels, beam, bias_V=0.015, light=0, tolerance=1e-11
    )


def populations(level):
    x, density = np.array(level.density_profile).T
    return level.density * np.array(
        [
            quad(lambda t: np.interp(t, x, density), a, b, points=x[(x > a) & (x < b)])[
                0
            ]
            / (b - a)
            for a, b in itertools.pairwise(EDGES)
        ]
    )


def identical():
    """The same object is supplied twice with independent optical channels."""
    energy = np.array([0.77, 0.29])
    flux = np.array([9e12, 3e12])
    cross = np.array([[0.6, 0.6, 1.4, 1.4], [4, 2, 1, 3]]) * 1e-10
    _, data = experiment([A, A], energy, flux, cross)
    # Both high-energy transitions are open. Equal cross sections remove f.
    optical_depth = (populations(A) @ WIDTH) * (cross[0, 0] + cross[0, 2])
    expected = np.array([np.exp(-optical_depth), 1.0])
    # Neither channel can absorb the 0.29 eV photons.
    _, disabled = experiment([A, A], energy[1:], flux[1:], cross[1:])
    inactive = [
        np.max(abs(disabled[key][field]))
        for key in ("impurity_1", "impurity_2")
        for field in ("conduction_excitation_cm3_s", "valence_excitation_cm3_s")
    ]
    # A single optical rate shared by both copies would yield equal occupations.
    if (
        np.max(abs(data["impurity_1"]["occupation"] - data["impurity_2"]["occupation"]))
        < 1e-5
    ):
        raise AssertionError("Distinct excitation rates failed to separate occupations")
    return {
        "analytic_transmission_fraction": np.max(
            abs(data["probe"]["transmitted_cm2_s"] / flux - expected)
        ),
        "disabled_excitation_cm3_s": max(inactive),
    }


def propagate(density, f, energy, flux, cross):
    """Integrate forward photon flux and its running integral in each cell."""
    channels = cross.reshape(len(energy), 2, 2).transpose(1, 2, 0)
    incident = np.ones(len(energy))
    rates = np.empty((2, 2, len(MID)))
    for i, depth in enumerate(MID):
        half_gap = (0.95 + 0.20 * depth) / 2
        threshold = half_gap + np.array(
            [[-A.offset_ev, A.offset_ev], [-B.offset_ev, B.offset_ev]]
        )
        active = channels * (energy >= threshold[:, :, None])
        fractions = np.column_stack((f[:, i], 1 - f[:, i]))
        probability = (density[:, i, None] * fractions)[:, :, None]
        attenuation = WIDTH[i] * np.sum(probability * active, axis=(0, 1))

        def transfer(_, state, attenuation=attenuation):
            beam = state[: len(energy)]
            return np.r_[-attenuation * beam, beam]

        result = solve_ivp(
            transfer,
            (0, 1),
            np.r_[incident, np.zeros_like(incident)],
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
        )
        if not result.success:
            raise ArithmeticError(result.message)
        incident, mean = np.split(result.y[:, -1], 2)
        rates[:, :, i] = active @ (mean * flux)
    return incident, rates


def currents(nodes):
    """Integrate inverse conductance in each half volume at fixed Fermi level."""
    z, w = np.polynomial.legendre.leggauss(10)
    width = np.r_[0, WIDTH, 0]
    left, right = width[:-1] / 2, width[1:] / 2
    slope = np.diff(nodes["potential_V"]) / (VT * (left + right))

    def current(sign, mobility, key, fermi):
        activity = np.exp(sign * nodes[fermi] / VT)
        resistance = activity / (mobility * nodes[key])

        def integrate(length):
            argument = sign * slope * length
            return np.exp(np.outer(argument, (1 + z) / 2)) @ (w / 2)

        total = left * resistance[:-1] * integrate(-left) + right * resistance[
            1:
        ] * integrate(right)
        return sign * Q * VT * np.diff(activity) / total

    return current(1, 4, "n_cm3", "Efn_eV"), current(-1, 2, "p_cm3", "Efp_eV")


def shared():
    """Two overlapping absorbers, carrier-specific thresholds and graded material."""
    energy = np.array([0.29, 0.45, 0.59, 0.77])
    flux = np.array([3e12, 5e12, 8e12, 4e12])
    cross = (
        np.array(
            [
                [2.0, 4.0, 3.0, 6.0],
                [1.7, 0.8, 0.9, 1.3],
                [1.2, 1.6, 0.8, 1.1],
                [0.3, 0.5, 1.4, 0.2],
            ]
        )
        * 1e-10
    )
    summary, data = experiment([A, B], energy, flux, cross)
    reverse, _ = experiment([B, A], energy, flux, cross[:, [2, 3, 0, 1]])
    tables = [data["impurity_1"], data["impurity_2"]]
    f = np.array([row["occupation"] for row in tables])
    density = np.array([populations(level) for level in (A, B)])
    transmission, rates = propagate(density, f, energy, flux, cross)
    optical = np.stack((f, 1 - f), axis=1) * density[:, None, :] * rates
    observed = np.array(
        [
            [row["conduction_excitation_cm3_s"], row["valence_excitation_cm3_s"]]
            for row in tables
        ]
    )
    probe = data["probe"]
    through = probe["transmitted_cm2_s"]
    lost = flux - through
    budgets = [
        abs(observed.sum(axis=(0, 1)) @ WIDTH - lost.sum()) / flux.sum(),
        np.max(abs(probe["absorbed_cm2_s"] - lost) / flux),
    ]

    # Direct electron and hole capture minus thermal and optical emission.
    nodes = data["nodes"]
    n, p = nodes["n_cm3"][1:-1], nodes["p_cm3"][1:-1]
    ni = 1e18 * np.exp(-(0.95 + 0.20 * MID) / (2 * VT))
    levels = (A, B)
    cn = np.array([1 / (t.tau_n * t.density) for t in levels])[:, None]
    cp = np.array([1 / (t.tau_p * t.density) for t in levels])[:, None]
    n1 = ni * np.exp(np.array([t.offset_ev for t in levels])[:, None] / VT)
    en, ep = cn * n1 + rates[:, 0], cp * ni**2 / n1 + rates[:, 1]
    expected_f = (cn * n + ep) / (cn * n + cp * p + en + ep)
    charge = np.sum(density * (np.array([[1], [0]]) - expected_f), axis=0)
    un = np.sum(density * ((1 - f) * cn * n - f * en), axis=0)
    up = np.sum(density * (f * cp * p - (1 - f) * ep), axis=0)
    recombination = nodes["recombination_cm3_s"][1:-1]
    jn, jp = currents(nodes)
    balance = np.r_[np.diff(jn) - Q * WIDTH * un, np.diff(jp) + Q * WIDTH * up]
    return {
        "transmission_fraction": np.max(abs(through / flux - transmission)),
        "excitation_relative_to_peak": np.max(
            np.max(abs(observed - optical), axis=2) / np.max(optical, axis=2)
        ),
        "photon_budget_relative_to_incident": max(budgets),
        "occupation_absolute": np.max(abs(f - expected_f)),
        "charge_per_nominal_site": np.max(abs(nodes["trap_charge_cm3"][1:-1] - charge))
        / (A.density + B.density),
        "two_carrier_rate_relative_to_peak": np.max(
            abs(np.array([un, up]) - recombination)
        )
        / np.max(abs(recombination)),
        "continuity_A_cm2": np.max(abs(balance)),
        "terminal_A_cm2": np.max(abs(jn + jp + summary["J_A_cm2"])),
        "order_independence_A_cm2": abs(summary["J_A_cm2"] - reverse["J_A_cm2"]),
    }


METHODS = (identical, shared)


def verify(method):
    errors = method()
    for metric, value in errors.items():
        if not 0 <= value <= LIMITS[metric]:
            raise AssertionError((metric, value, LIMITS[metric]))
    return errors


if __name__ == "__main__":
    result = {method.__name__: verify(method) for method in METHODS}
    print(json.dumps({"errors": result}, allow_nan=False, indent=2))
