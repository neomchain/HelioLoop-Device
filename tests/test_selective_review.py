"""Independent boundary solution for the dark intrinsic selective-contact probes."""

import json
from dataclasses import replace

import numpy as np
from scipy.constants import elementary_charge as q
from scipy.constants import epsilon_0

from helioloop_device import Device
from validation.acprobe.probe import GRID, VT
from validation.flux.run import flux_solution
from validation.selective.check import HERE, LIMITS, analytic, jobs, reservoir_response

FREQUENCIES = np.r_[0.0, GRID]
CELLS = 160
MESH_LIMIT = LIMITS["flux_complex_relative_160"]


def derivatives(k_squared):
    """Map the two endpoint values of y'' = k² y to y'(0), y'(1)."""
    k = np.sqrt(k_squared)
    c = np.cosh(k)
    return k / np.sinh(k) * np.array([[-c, 1], [-1, c]])


def boundary_solution(project, frequency):
    """Eliminate the interior analytically before applying the four contact laws."""
    (film,) = project.layers
    (trap,) = film.traps
    assert film.doping == 0 and film.mu_n == film.mu_p and film.nc == film.nv
    assert trap.offset_ev == trap.density == 0 and trap.distribution == "single"
    assert project.statistics_convention == "legacy-25.9mV"
    length = film.width_um * 1e-4
    diffusion = VT * film.mu_n
    ni = film.nc * np.exp(-film.eg / (2 * VT))
    b = q * ni * length**2 / (epsilon_0 * film.eps / 100 * VT)
    transit = length**2 / diffusion
    s = 2j * np.pi * frequency * transit

    # Unknowns are fractional densities [nL, nR, pL, pR]. The SRH loss
    # enters both continuity equations and doubles in their sum.
    n, p = np.vsplit(np.eye(4), 2)
    pair = derivatives(s + transit / (trap.tau_n + trap.tau_p)) @ (n + p)
    charge = derivatives(s + 2 * b) @ (n - p)
    # With unit potential rise, U' = 1 + field @ densities. The secant
    # subtraction enforces both prescribed endpoint potentials.
    field = b / (s + 2 * b) * (charge - np.diff(n - p, axis=0))
    jn = (pair + charge) / 2 - field
    jp = (charge - pair) / 2 - field
    speeds = np.array([project.left_contact, project.right_contact])
    rn, rp = (speeds * length / diffusion).T
    signed = np.array([1.0, -1.0])
    laws = np.vstack([jn - (signed * rn)[:, None] * n, jp + (signed * rp)[:, None] * p])
    rhs = np.ones((4, 2))
    # Column two holds the right hole electrochemical perturbation at zero.
    # At unit U_R the reservoir target density perturbation is then -1.
    rhs[3, 1] += rp[1]
    change = np.linalg.solve(laws, rhs)
    conduction = 2 - (jn + jp) @ change
    displacement = s / b * (1 + field @ change)
    ends = q * film.mu_n * ni / length * (conduction + displacement)
    np.testing.assert_allclose(ends[0], ends[1], rtol=1e-10, atol=0)
    return ends[0]


def test_independent_selective_admittance():
    assert MESH_LIMIT == 1e-5
    largest = np.zeros((2, 2))
    cases = set()
    for label, project, _, _ in jobs():
        cases.add((project.left_contact, project.right_contact))
        device = Device(replace(project, cells_per_layer=CELLS))
        state = device.equilibrium()
        for frequency in FREQUENCIES:
            exact = boundary_solution(project, frequency)
            transfer = np.asarray(analytic(project, frequency))
            flux = flux_solution(device, state, frequency)
            note = f"{label} at {frequency} Hz"
            np.testing.assert_allclose(transfer, exact, rtol=1e-9, atol=0, err_msg=note)
            np.testing.assert_allclose(
                flux,
                np.broadcast_to(transfer, flux.shape),
                rtol=MESH_LIMIT,
                atol=0,
                err_msg=note,
            )
            errors = [abs(transfer / exact - 1), abs(flux / transfer - 1).max(axis=0)]
            largest = np.maximum(largest, errors)
    assert len(cases) == 12 and len(FREQUENCIES) == 8
    print("maximum relative errors for transfer and finite volumes", largest)


def test_carrier_and_contact_symmetry():
    for _, project, _, _ in jobs():
        left, right = project.left_contact, project.right_contact
        exchange = replace(project, left_contact=left[::-1], right_contact=right[::-1])
        reflect = replace(project, left_contact=right, right_contact=left)
        for frequency in FREQUENCIES:
            y, split = analytic(project, frequency)
            swapped, other = analytic(exchange, frequency)
            mirrored, _ = analytic(reflect, frequency)
            np.testing.assert_allclose([swapped, mirrored], y, rtol=1e-10, atol=0)
            if frequency == 0:
                # Superposing the two complementary omitted drives leaves
                # the full drive plus a pure equilibrium shift at DC.
                np.testing.assert_allclose(split + other, y, rtol=1e-10, atol=0)


def test_pair_lifetime_sensitivity():
    # Opposing slow channels excite the neutral pair mode. Shorten the pair
    # lifetime by 20, independently varying the two capture times.
    original = next(p for name, p, _, _ in jobs() if name == "lprn")
    film = original.layers[0]
    trap = replace(film.traps[0], tau_n=2e-8, tau_p=8e-8)
    project = replace(
        original, layers=(replace(film, traps=(trap,)),), cells_per_layer=CELLS
    )
    device = Device(project)
    state = device.equilibrium()
    for f in (0.0, 1e6):
        changed = analytic(project, f)
        assert abs(changed[0] / analytic(original, f)[0] - 1) > 1e-4
        np.testing.assert_allclose(
            changed, boundary_solution(project, f), rtol=1e-9, atol=0
        )
        flux = flux_solution(device, state, f)
        np.testing.assert_allclose(
            flux, np.broadcast_to(changed, flux.shape), rtol=MESH_LIMIT, atol=0
        )


def test_native_contact_signs_and_units():
    # Use distinct complex amplitudes so that permutations and conjugation fail.
    reservoir = np.array([[0.7j, 0.4], [1.0, -0.35j]])
    surface = np.array([[0.2, 0.1 + 0.2j], [0.9j, 0.8]])
    potential = np.array([0.0, -1.0])
    records = json.loads((HERE / "native.json").read_text(encoding="utf8"))["samples"]
    residuals = []
    for label, project, _, _ in jobs():
        film = project.layers[0]
        ni = film.nc * np.exp(-film.eg / (2 * VT))
        # Particle excess relative to the corresponding contact target.
        n = ni * (potential + surface[:, 0])
        p = -ni * (potential + surface[:, 1])
        n_target = ni * (potential + reservoir[:, 0])
        p_target = -ni * (potential + reservoir[:, 1])
        diff = np.column_stack([n - n_target, p - p_target])
        speeds = np.array([project.left_contact, project.right_contact])
        outward_flux = speeds * diff
        to_right = outward_flux * np.array([[-1], [1]])
        currents = to_right * np.array([-q, q]) * 1e3
        ends = np.zeros((2, 16))
        ends[:, 1] = [0, film.width_um]
        ends[:, 10] = potential
        ends[:, 2:6:2], ends[:, 3:6:2] = currents.real, currents.imag
        ends[:, 12:16:2], ends[:, 13:16:2] = surface.real, surface.imag
        recovered = reservoir_response(project, {"ac_endpoints": ends})
        np.testing.assert_allclose(recovered, reservoir, atol=1e-13, rtol=0)
        # Descriptive measurement, separate from the predeclared Y checks.
        observed = reservoir_response(project, records[label])
        residuals.append(abs(observed - [[0, 0], [1, 0]]))
    print("maximum inferred drive residuals at 1 MHz", np.max(residuals, axis=0))
