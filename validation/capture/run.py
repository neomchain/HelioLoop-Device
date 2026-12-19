"""Independent capture checks. Run with python -m validation.capture.run."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.constants import Boltzmann, epsilon_0
from scipy.constants import elementary_charge as Q
from scipy.integrate import quad, quad_vec

from helioloop_device import (
    Device,
    Layer,
    LinearResponse,
    MultiTrap,
    Profile,
    Project,
    Transition,
    Trap,
)

HERE = Path(__file__).resolve().parent
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))
TABLE = (
    (-0.19, 1.1e-15, 7.1e-15),
    (-0.048, 3.3e-15, 1.3e-15),
    (0.016, 1.4e-15, 5.6e-15),
    (0.061, 8.0e-15, 2.3e-15),
    (0.19, 2.6e-15, 4.9e-15),
)
VELOCITIES = (1.2e7, 7.6e6)
# Sharp peaks deliberately fall between the prescribed mesh faces.
FIRST = ((0, 0.6), (0.213, 0.3), (0.231, 5.0), (0.25, 0.3), (1, 1.4))
SECOND = ((0, 1.6), (0.37, 0.2), (0.819, 2.4), (1, 0.4))
OMEGA = (1e3, 1e5)


def mean_scale(points, a, b):
    """Integrate over normalized depth including each interior corner."""
    x, s = np.array(points).T
    if a == b:
        return np.interp(a, x, s)
    area, _ = quad(lambda t: np.interp(t, x, s), a, b, points=x[(x > a) & (x < b)])
    return area / (b - a)


def local_rates(an, ap, en, ep, initial_charge):
    """Solve the normalized state generator and full harmonic perturbation."""
    generator = np.diag(an + ep, -1) + np.diag(ap + en, 1)
    generator -= np.diag(generator.sum(axis=0))
    size = len(generator)
    constrained = -generator
    constrained[-1] = 1
    probability = np.linalg.solve(constrained, np.eye(size)[-1])
    charge = initial_charge - np.arange(size)
    electron = np.r_[an, 0] - np.r_[0, en]
    hole = np.r_[0, ap] - np.r_[ep, 0]

    # Perturbation coordinates are u, Fn/kT and Fp/kT.
    source = np.zeros((size, 3))
    flows = np.outer(an * probability[:-1], [1, 1, 0]) + np.outer(
        ap * probability[1:], [1, 0, 1]
    )
    source[1:] += flows
    source[:-1] -= flows
    static = np.linalg.solve(constrained, np.vstack((source[:-1], np.zeros(3))))
    terms = []
    for omega in OMEGA:
        dynamic = np.linalg.solve(1j * omega * np.eye(size) - generator, source)
        terms.append(np.array([charge, -electron, hole]) @ (dynamic - static))
    return (
        probability,
        charge @ probability,
        electron @ probability,
        hole @ probability,
        np.array(terms),
    )


def ensemble(distribution, width, sign):
    """Integrate the truncated probability density directly in eV."""
    center, density = 0.011, 4.0e13
    trap = Trap(
        offset_ev=center,
        charge=sign,
        density=density,
        distribution=distribution,
        width_ev=width,
        bins=32,
        capture_table=TABLE,
        thermal_velocities=VELOCITIES,
        density_profile=FIRST,
    )
    layer = Layer(
        "film", 1.0, 0, eg=0.96, nc=1e18, nv=1e18, mu_n=2, mu_p=1, traps=(trap,)
    )
    device = Device(
        Project(
            "capture",
            (layer,),
            temperature=330,
            reference_temperature=300,
            mesh_fractions=((0, 0.34, 0.57, 1),),
        )
    )
    # A prescribed carrier state isolates the local response from transport.
    vt = Boltzmann * 330 / Q
    thermal = np.sqrt(330 / 300)
    ni = 1e18 * thermal**3 * np.exp(-0.96 / (2 * vt))
    n, p = ni * np.exp([1.4, 0.8])
    energies, sn, sp = np.array(TABLE).T
    support = {
        "uniform": (-1, 1),
        "gaussian": (-4, 4),
        "exponential": (-6, 6),
        "tail": (-6, 0),
        "tail_up": (0, 6),
    }
    lo, hi = center + width * np.array(support[distribution])
    scales = np.array([1, 1e3, 1e3])

    def integrand(e):
        x = (e - center) / width
        if distribution == "uniform":
            weight = 1.0
        elif distribution == "gaussian":
            weight = np.exp(-(x**2) / 2)
        else:
            weight = np.exp(-abs(x))
        cn = np.array([np.interp(e, energies, sn) * VELOCITIES[0] * thermal])
        cp = np.array([np.interp(e, energies, sp) * VELOCITIES[1] * thermal])
        prob, z, u, v, blocks = local_rates(
            cn * n,
            cp * p,
            cn * ni * np.exp(e / vt),
            cp * ni * np.exp(-e / vt),
            int(sign == "donor"),
        )
        # Scale rows for error control in vector quadrature.
        return (
            weight
            * np.r_[1, prob[1], z, u / 1e3, v / 1e3, (blocks / scales[:, None]).ravel()]
        )

    value, error = quad_vec(
        integrand, lo, hi, points=[center, *energies], epsrel=1e-11, epsabs=1e-12
    )
    if error > 1e-9 * np.linalg.norm(value):
        raise ArithmeticError("Energy reference failed to converge")
    value /= value[0]
    expected = value[5:].reshape(-1, 3, 3) * scales[:, None]
    local_density = density * mean_scale(FIRST, 0, 0.34)
    dark = device.equilibrium()
    y = np.tile([0.0, 1.4, -0.8], device.count)
    details = {}
    carriers = device.fields(y, details)
    charge = device.trap_charge(*carriers[:2])[0][1] / local_density
    rate = details["srh_cm3_s"][1] / local_density
    ac = LinearResponse(device, replace(dark, variables=y))
    errors = []
    for omega, block in zip(OMEGA, expected):
        delta = ac.matrix(omega) - ac.jac - 1j * omega * ac.mass
        actual = delta[3:6, 3:6].toarray() / (Q * 0.34e-4 * local_density)
        errors.extend(np.max(abs(actual - block), axis=1) / np.max(abs(block), axis=1))
    return {
        "occupation_absolute": abs(details["trap_1_occupation"][1] - value[1]),
        "charge_per_site": abs(charge - value[2]),
        "pair_rate_relative": np.max(abs(rate / (1e3 * value[3:5]) - 1)),
        "AC_block_row_relative": max(errors),
        "equilibrium_pair_cm3_s": np.max(abs(device.fields(dark.variables)[-1])),
    }


def energy():
    cases = (
        ("uniform", 0.106, "donor"),
        ("gaussian", 0.032, "acceptor"),
        ("exponential", 0.023, "donor"),
        ("tail", 0.023, "acceptor"),
        ("tail_up", 0.023, "donor"),
    )
    results = [ensemble(*case) for case in cases]
    return {key: max(row[key] for row in results) for key in results[0]}


def graded_film():
    trap = Trap(
        density=8e13,
        charge="donor",
        offset_ev=0.005,
        capture_table=TABLE,
        thermal_velocities=VELOCITIES,
        density_profile=FIRST,
    )
    center = MultiTrap(
        4e13,
        1,
        (Transition(-0.032, 3e-8, 4e-8, 1.5), Transition(0.028, 5e-8, 2e-8, 0.7)),
        density_profile=SECOND,
    )
    return Layer(
        "graded",
        0.9,
        1.5e13,
        eg=0.96,
        nc=1e18,
        nv=1e18,
        mu_n=4,
        mu_p=2,
        traps=(trap,),
        multivalent=(center,),
    )


def spatial():
    """Compare two distinct profiles within one layer after a trap-free layer."""
    layer = graded_film()
    leading = replace(layer, width_um=0.2, traps=(), multivalent=())
    faces = np.array([0, 0.01, 0.21, 0.36, 0.46, 0.81, 0.99, 1])
    vt = Boltzmann * 300 / Q
    ni = 1e18 * np.exp(-0.96 / (2 * vt))
    n, p = ni * np.exp([1.4, 0.8])
    x, sn, sp = np.array(TABLE).T
    cn, cp = (
        np.interp(0.005, x, sn) * VELOCITIES[0],
        np.interp(0.005, x, sp) * VELOCITIES[1],
    )
    values = []
    for rows in (
        [(0.005, cn, cp, 1)],
        [(-0.032, 3e-8, 4e-8, 1.5), (0.028, 5e-8, 2e-8, 0.7)],
    ):
        e, cn, cp, g = np.array(rows).T
        _, z, u, _, _ = local_rates(
            cn * n,
            cp * p,
            cn * ni * np.exp(e / vt) / g,
            cp * ni * np.exp(-e / vt) * g,
            1,
        )
        values.append((z, u))
    err = {
        "spatial_charge_per_site": 0,
        "spatial_rate_relative_to_peak": 0,
        "inventory_relative": 0,
    }
    for common in (False, True):
        graded = replace(
            layer,
            profiles=(Profile("trap_scale", ((0, 0.5), (1, 1.8))),) if common else (),
        )
        device = Device(
            Project(
                "spatial", (leading, graded), mesh_fractions=((0, 0.3, 1), tuple(faces))
            )
        )
        y = np.tile([0.0, 1.4, -0.8], device.count)
        electrons, holes, _, _, rate = device.fields(y)
        z = device.trap_charge(electrons, holes)[0]
        expected = np.zeros((device.count, 2))
        for j, (a, b) in enumerate(zip(faces, np.r_[faces[1:], 1]), 3):
            density = np.array(
                [8e13 * mean_scale(FIRST, a, b), 4e13 * mean_scale(SECOND, a, b)]
            )
            expected[j] = (0.5 + 1.3 * (a + b) / 2 if common else 1) * (
                density @ values
            )
        err["spatial_charge_per_site"] = max(
            err["spatial_charge_per_site"], np.max(abs(z - expected[:, 0])) / 1.2e14
        )
        err["spatial_rate_relative_to_peak"] = max(
            err["spatial_rate_relative_to_peak"],
            np.max(abs(rate - expected[:, 1])) / np.max(abs(expected[:, 1])),
        )
        if not common:
            # Charge and net capture are two independent linear combinations of the inventories.
            amounts = np.linalg.solve(
                np.array(values).T, [z @ device.width, rate @ device.width]
            )
            exact = 0.9e-4 * np.array(
                [8e13 * mean_scale(FIRST, 0, 1), 4e13 * mean_scale(SECOND, 0, 1)]
            )
            err["inventory_relative"] = np.max(abs(amounts / exact - 1))
    return err


def transport():
    """Verify charge, carrier continuity and refinement in an illuminated film."""
    layer = graded_film()
    history = []
    balances = []
    for count in (20, 40, 80):
        device = Device(
            Project("conservation", (layer,), cells_per_layer=count, tolerance=1e-11)
        )
        state = device.solve(0.04, 0.05)
        nodes, faces = device.profile(state)
        dx = layer.width_um * 1e-4 / count
        charge = (
            nodes["p_cm3"] - nodes["n_cm3"] + layer.doping + nodes["trap_charge_cm3"]
        )
        displacement = layer.eps * epsilon_0 / 100 * faces["field_V_cm"]
        gauss = np.diff(displacement) - Q * dx * charge[1:-1]
        pair_current = Q * dx * (nodes["srh_cm3_s"] - nodes["generation_cm3_s"])[1:-1]
        jn, jp = faces["Jn_A_cm2"], faces["Jp_A_cm2"]
        response = LinearResponse(device, state)
        ac = [response.terminals(freq) for freq in (10, 1e4, 1e7)]
        balances.append(
            [
                np.max(abs(gauss)),
                np.max(
                    abs(np.r_[np.diff(jn) - pair_current, np.diff(jp) + pair_current])
                ),
                np.ptp(jn + jp),
                max(r.mismatch / abs(r.right) for r in ac),
            ]
        )
        history.append(
            [
                device.terminal(state)[1],
                dx * np.sum(nodes["srh_cm3_s"][1:-1]),
                ac[1].admittance,
            ]
        )
    # Four fresh nonlinear solves at the finest mesh, no linearized derivatives.
    h = 1e-3
    currents = [
        device.terminal(device.solve(state.internal_v + k * h, state.light, state))[1]
        for k in (-2, -1, 1, 2)
    ]
    slope = np.dot([1, -8, 8, -1], currents) / (12 * h)
    history = np.asarray(history)
    change = np.max(abs(np.diff(history, axis=0) / history[1:]), axis=1)
    gauss, continuity, spread, mismatch = np.max(balances, axis=0)
    return {
        "gauss_C_cm2": gauss,
        "continuity_A_cm2": continuity,
        "current_spread_A_cm2": spread,
        "AC_terminal_relative": mismatch,
        "DC_derivative_relative": abs(response.admittance(0) / slope - 1),
        "mesh_change_relative": change[-1],
        "mesh_change_ratio": change[-1] / change[0],
    }


METHODS = (energy, spatial, transport)


def verify(method):
    errors = method()
    for metric, value in errors.items():
        if not 0 <= value <= LIMITS[metric]:
            raise AssertionError((metric, value, LIMITS[metric]))
    return errors


if __name__ == "__main__":
    result = {method.__name__: verify(method) for method in METHODS}
    print(json.dumps({"errors": result}, allow_nan=False, indent=2))
