"""Continuous two-layer DC cross-check in carrier densities, independent of Device."""

from dataclasses import replace

import numpy as np
from scipy.constants import Boltzmann, epsilon_0
from scipy.constants import elementary_charge as q
from scipy.integrate import solve_bvp


def solve(project, maximum, tol, step, max_nodes):
    """Return short-circuit and upper-bias currents with residual diagnostics.

    Each layer uses a local coordinate t from 0 to 1. The two independent
    segments share the collocation nodes, with joining constraints in bc.
    """
    a, b = project.layers
    (trap,) = a.traps
    if (
        replace(a, name=b.name, doping=b.doping, width_um=b.width_um) != b
        or a.profiles
        or a.multivalent
        or a.doping_end is not None
        or a.radiative
        or a.auger_n
        or a.auger_p
        or a.absorption_table
        or a.absorption_grid
        or a.refractive_index
        or a.pair_yield != 1
        or trap.density
        or trap.offset_ev
        or trap.density_profile
        or trap.capture_table
        or trap.distribution != "single"
        or a.vsat_n
        or a.vsat_p
        or project.series
        or project.shunt_conductance
        or project.interface_s
        or project.sheet_charge
        or project.interface_traps
        or project.left_work_function is not None
        or project.right_work_function is not None
        or project.temperature != 300
        or project.reference_temperature not in (None, 300)
        or project.generation_profile
        or project.front_transmission != 1
        or project.front_reflection
        or project.rear_reflection
        or project.rear_illumination
        or project.angle_deg
        or project.opposite_spectrum
        or project.thermionic
        or project.richardson_masses
        or project.barriers
        or any(
            s is None or not np.isfinite(s) or s <= 0
            for s in (*project.left_contact, *project.right_contact)
        )
        or project.statistics_convention not in ("si", "legacy-25.9mV")
        or not (a.doping > 0 > b.doping)
    ):
        raise ValueError(
            "Only the archived neutral SRH homojunction controls are supported"
        )
    vt = Boltzmann * 300 / q if project.statistics_convention == "si" else 0.0259
    D = max(a.doping, -b.doping)
    ni = np.sqrt(a.nc * a.nv) * np.exp(-a.eg / (2 * vt)) / D
    offsets = np.array([0, a.width_um * 1e-4])[:, None]
    lengths = np.array([a.width_um, b.width_um])[:, None] * 1e-4
    L = lengths.sum()
    dop = np.array([a.doping, b.doping])[:, None] / D
    permittivity = a.eps * epsilon_0 / 100
    strength = L * q * D / (permittivity * vt)
    contacts = np.arcsinh(dop[:, 0] / (2 * ni))
    flux = 0
    if project.spectrum:
        ((wl, flux),) = project.spectrum
        if wl != 650 or a.eg > 1.90:
            raise ValueError("Only matched above-gap single wavelength fixtures")

    def poisson(t, values):
        u, e = values.reshape(2, 2, -1).transpose(1, 0, 2)
        rho = 2 * ni * np.sinh(u) - dop
        return np.stack((lengths * e / L, lengths * strength * rho), axis=1).reshape(
            values.shape
        )

    def neutral(left, right):
        return np.r_[
            left[0] - contacts[0], right[2] - contacts[1], right[:2] - left[2:]
        ]

    # Abrupt depletion estimate seeds only the equilibrium Poisson solve.
    w = np.sqrt(
        2 * (contacts[0] - contacts[1]) * L / strength / (1 / dop[0, 0] - 1 / dop[1, 0])
    )
    nodes = np.linspace(0, 1, 101)
    x = offsets + lengths * nodes
    edge = offsets[1, 0] - w / dop
    delta = np.where(dop > 0, np.maximum(x - edge, 0), np.minimum(x - edge, 0))
    e = -strength * dop * delta
    u = contacts[:, None] + 0.5 * e * delta / L
    eq = solve_bvp(
        poisson,
        neutral,
        nodes,
        np.stack((u, e), axis=1).reshape(4, -1),
        tol=tol,
        max_nodes=max_nodes,
    )
    if not eq.success:
        raise ArithmeticError(f"Equilibrium failure {eq.message}")
    u, e = eq.y.reshape(2, 2, -1).transpose(1, 0, 2)
    zero = np.zeros_like(u)
    guess = np.stack(
        (u, e, ni * np.exp(u), ni * np.exp(-u), zero, zero), axis=1
    ).reshape(12, -1)

    def rates(t, values):
        _u, e, n, p, jn, jp = values.reshape(2, 6, -1).transpose(1, 0, 2)
        grad = e / L
        rhs = strength * (n - p - dop)
        dn = grad * n + jn / (q * D * vt * a.mu_n)
        dp = -grad * p - jp / (q * D * vt * a.mu_p)
        recombination = (
            D * (n * p - ni**2) / (trap.tau_p * (n + ni) + trap.tau_n * (p + ni))
        )
        generation = flux * a.alpha * np.exp(-a.alpha * (offsets + lengths * t))
        source = q * (recombination - generation)
        return (
            lengths[:, None, :] * np.stack((grad, rhs, dn, dp, source, -source), axis=1)
        ).reshape(values.shape)

    def bc(left, right):
        def surface(y, i, speeds, voltage, sign):
            u, _, n, p, jn, jp = y
            return [
                u - contacts[i] - voltage / vt,
                jn - sign * q * D * speeds[0] * (n - ni * np.exp(contacts[i])),
                jp + sign * q * D * speeds[1] * (p - ni * np.exp(-contacts[i])),
            ]

        return np.r_[
            surface(left[:6], 0, project.left_contact, 0, 1),
            surface(right[6:], 1, project.right_contact, v, -1),
            right[:6] - left[6:],
        ]

    out = []
    grid = eq.x
    for v in np.linspace(0, maximum, 1 + int(np.ceil(maximum / step))):
        solution = solve_bvp(
            rates, bc, grid, guess, tol=tol, bc_tol=1e-9, max_nodes=max_nodes
        )
        if not solution.success:
            raise ArithmeticError(f"{v:g} V {solution.message}")
        probe = solution.sol(
            np.sort(np.r_[solution.x, solution.x[:-1] + np.diff(solution.x) / 2])
        )
        if not np.all(np.isfinite(probe)) or np.min(probe[[2, 3, 8, 9]]) <= 0:
            raise ArithmeticError(
                f"{v:g} V nonphysical density {probe[[2, 3, 8, 9]].min() * D}"
            )
        if v == 0 or v == maximum:
            current = -np.r_[probe[4] + probe[5], probe[10] + probe[11]]
            out.append(
                {
                    "voltage_V": float(v),
                    "current_A_cm2": float(current[-1]),
                    "spread_A_cm2": float(np.ptp(current)),
                    "nodes": len(solution.x),
                    "minimum_cm3": float(np.min(probe[[2, 3, 8, 9]]) * D),
                    "max_rms_residual": float(max(solution.rms_residuals)),
                    "bc_residual": float(
                        max(abs(bc(solution.y[:, 0], solution.y[:, -1])))
                    ),
                }
            )
        grid, guess = solution.x, solution.y
    return out
