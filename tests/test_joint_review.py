"""Seven local unknowns, independently solved at a discontinuous interface."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.constants import Boltzmann, electron_mass, epsilon_0, h
from scipy.constants import elementary_charge as Q
from scipy.optimize import least_squares
from scipy.special import expit

from helioloop_device import Device, InterfaceTrap, Layer, LinearResponse, Project
from helioloop_device.engine import State

# Predeclared conditions and limits in docs/JointReview.md.
CASES = {
    "slow": (300, (9, 35)),
    "middle": (300, (8600, 24000)),
    "fast": (300, (4e7, 1.8e7)),
    "cold": (265, None),
    "warm": (335, None),
}
INJECT = np.array([[-0.48, 1.3, -0.85], [0.8, 0.15, 0.52]])
EXTRACT = np.array([[-0.48, -0.10, 0.85], [0.8, -1.25, 0.4]])
SIGN = np.array([1.0, -1.0])
POINTS, WEIGHTS = np.polynomial.legendre.leggauss(12)


def project(name, charge):
    t, speeds = CASES[name]
    return Project(
        "two reservoirs",
        (
            Layer(
                "left",
                0.24,
                0,
                eg=0.88,
                chi=4.05,
                eps=8.5,
                nc=3e18,
                nv=7e18,
                mu_n=4,
                mu_p=0.45,
                traps=(),
            ),
            Layer(
                "right",
                0.51,
                0,
                eg=0.96,
                chi=4,
                eps=13.9,
                nc=11e18,
                nv=1.5e18,
                mu_n=0.7,
                mu_p=2.6,
                traps=(),
            ),
        ),
        temperature=t,
        reference_temperature=300,
        cells_per_layer=3,
        interface_traps=(InterfaceTrap(1150, 9800, 6100, 270, 0.44, 3e10, charge),),
        thermionic=(speeds,) if speeds else (),
        richardson_masses=() if speeds else ((0.2, 0.6),),
        sheet_charge=(-6e9,),
        spectrum=(),
    )


def richardson(masses, thermal_energy):
    """Maxwellian positive normal velocity times the spin-degenerate DOS."""
    mass = electron_mass * np.asarray(masses)
    states = 2 * (2 * np.pi * mass * thermal_energy / h**2) ** 1.5
    velocity = np.sqrt(thermal_energy / (2 * np.pi * mass))
    return states * velocity / 1e4


class Reservoirs:
    """Coupled n,p activities on both sides, two transfer fluxes and one logit."""

    def __init__(self, p):
        t = p.temperature
        thermal = np.sqrt(t / p.reference_temperature)
        self.vt = vt = Boltzmann * t / Q
        trap = p.interface_traps[0]
        self.speeds = thermal * np.array(
            [[trap.sn_left, trap.sn_right], [trap.sp_left, trap.sp_right]]
        )
        self.donor = float(trap.charge == "donor")
        self.count = trap.density
        self.fixed = p.sheet_charge[0]
        self.half = np.array(
            [m.width_um * 1e-4 / (2 * p.cells_per_layer) for m in p.layers]
        )
        self.cap = epsilon_0 / 100 * np.array([m.eps for m in p.layers]) / self.half
        self.diff = vt * np.array([[m.mu_n, m.mu_p] for m in p.layers]).T
        dos = thermal**3 * np.array([[m.nc, m.nv] for m in p.layers]).T
        edges = np.array([[-m.chi, -m.chi - m.eg] for m in p.layers]).T
        fermi = edges[:, 0].mean()
        level = edges[1].max() + trap.above_ev
        self.zero = dos * np.exp(SIGN[:, None] * (fermi - edges) / vt)
        self.emission = dos * np.exp(SIGN[:, None] * (level - edges) / vt)
        if p.richardson_masses:
            flux = richardson(p.richardson_masses[0], Boltzmann * t)
        else:
            flux = thermal * np.array(p.thermionic[0]) * dos.min(axis=1)
        saddle = np.array([edges[0].max(), edges[1].min()])
        self.transfer = flux * np.exp(SIGN * (fermi - saddle) / vt)
        self.scale = (self.emission * self.speeds).sum()

    def equations(self, z, nodes):
        activity = np.exp(z[:4].reshape(2, 2))
        crossing = z[4:6] * self.scale
        filled = expit(z[6])
        charge = self.count * (self.donor - filled)
        u = nodes[:, 0]
        face = (self.cap @ u + Q * (self.fixed + charge) / self.vt) / self.cap.sum()
        # Independently integrate the drift-diffusion resistance by quadrature.
        sample = (u[:, None] + face + (face - u[:, None]) * POINTS) / 2
        integral = np.exp(-SIGN[:, None, None] * sample) @ WEIGHTS * self.half / 2
        source = np.exp(SIGN[:, None] * nodes[:, 1:].T)
        arrival = self.diff * self.zero * (source - activity) / integral
        factor = np.exp(SIGN * face)
        density = self.zero * factor[:, None] * activity
        available = np.array([1 - filled, filled])[:, None]
        capture = self.speeds * (density * available - self.emission * (1 - available))
        transfer = self.transfer * factor
        # Each particle flux is positive from its adjacent center to the sheet.
        # The explicit barrier flux avoids cancellation for very high transfer.
        balance = (arrival - capture - crossing[:, None] * SIGN) / self.scale
        jump = (transfer * (activity[:, 0] - activity[:, 1]) - crossing) / (
            self.scale + transfer
        )
        rate = SIGN @ capture.sum(axis=1) / self.scale
        residual = np.r_[balance.ravel(), jump, rate]
        local = np.column_stack(
            [charge * self.cap / self.cap.sum(), -arrival[0], arrival[1]]
        )
        return residual, local, capture

    def solve(self, nodes):
        initial = np.r_[(SIGN[:, None] * nodes[:, 1:].T).ravel(), 0.0, 0.0, 0.0]
        fit = least_squares(
            lambda z: self.equations(z, nodes)[0],
            initial,
            jac="3-point",
            ftol=1e-14,
            xtol=1e-14,
            gtol=1e-14,
        )
        assert fit.success and max(abs(fit.fun)) < 1e-10
        return fit.x

    def dynamic(self, z, nodes, omega):
        """Retain all seven equations. Differentiate with centered differences."""

        def values(x):
            residual, local, _ = self.equations(x[:7], x[7:].reshape(2, 3))
            return np.r_[residual, local.ravel()]

        x = np.r_[z, nodes.ravel()]
        delta = 2e-4
        jac = np.column_stack(
            [
                (
                    values(x - 2 * d)
                    - 8 * values(x - d)
                    + 8 * values(x + d)
                    - values(x + 2 * d)
                )
                / (12 * delta)
                for d in np.eye(len(x)) * delta
            ]
        ).astype(complex)
        f = expit(z[6])
        jac[6, 6] -= 1j * omega * self.count * f * (1 - f) / self.scale
        change = np.linalg.solve(jac[:7, :7], -jac[:7, 7:])
        return jac[7:, 7:] + jac[7:, :7] @ change


def variables(device, nodes):
    y = np.zeros((device.count, 3), dtype=nodes.dtype)
    i = device.faces[0]
    y[i : i + 2] = nodes
    return y.ravel()


def measured(device, nodes):
    y = variables(device, nodes)
    details = {}
    _, _, jn, jp, _ = device.fields(y, details)
    i = device.faces[0]
    section = slice(i, i + 2)
    loss = details["interface_cm3_s"][section] * device.width[section]
    charged = details.get("interface_charge_cm3", np.zeros(device.count))[section]
    local = np.column_stack(
        [
            charged * device.width[section],
            SIGN * jn[i] / Q - loss,
            SIGN * jp[i] / Q + loss,
        ]
    )
    occupancy = details.get("interface_occupation", np.zeros(device.count))[i + 1]
    return occupancy, local, loss.sum()


def relative(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


def dc_errors(p, nodes):
    ref = Reservoirs(p)
    z = ref.solve(nodes)
    _, local, capture = ref.equations(z, nodes)
    filled, rows, loss = measured(Device(p), nodes)
    assert loss * (1 if np.array_equal(nodes, INJECT) else -1) > 0
    return {
        "occupation": abs(filled - expit(z[6])),
        "loss": relative(loss, capture[0].sum()),
        "electron": relative(rows[:, 1], local[:, 1]),
        "hole": relative(rows[:, 2], local[:, 2]),
        "charge": relative(rows[:, 0], local[:, 0]),
        "current": abs(rows[:, 1:].sum()) / ref.scale,
        "pair": abs(SIGN @ capture.sum(axis=1)) / ref.scale,
    }


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("charge", ("acceptor", "donor"))
@pytest.mark.parametrize("nodes", (INJECT, EXTRACT))
def test_seven_equations(case, charge, nodes):
    errors = dc_errors(project(case, charge), nodes)
    assert errors["occupation"] < 1e-8
    for k in ("loss", "electron", "hole", "charge"):
        assert errors[k] < 1e-7
    assert max(errors["current"], errors["pair"]) < 1e-9


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("charge", ("acceptor", "donor"))
def test_equal_quasi_fermi_levels(case, charge):
    nodes = INJECT.copy()
    nodes[:, 1:] = 0.0
    p = project(case, charge)
    ref = Reservoirs(p)
    z = ref.solve(nodes)
    _, local, capture = ref.equations(z, nodes)
    filled, rows, loss = measured(Device(p), nodes)
    assert abs(filled - expit(z[6])) < 1e-8
    flux = np.r_[local[:, 1:].ravel(), capture.ravel(), rows[:, 1:].ravel(), loss]
    assert max(abs(flux)) / ref.scale < 1e-9


def test_separate_model_limits():
    p = project("middle", "acceptor")
    high = replace(p, thermionic=((1e13, 1e13),))
    continuous = replace(p, thermionic=())
    f, local, loss = measured(Device(high), INJECT)
    f0, rows0, loss0 = measured(Device(continuous), INJECT)
    assert abs(f - f0) < 1e-6
    assert relative(loss, loss0) < 1e-6
    for k in range(3):
        assert relative(local[:, k], rows0[:, k]) < 1e-6
    trap = p.interface_traps[0]
    weak = replace(
        trap,
        **{
            k: getattr(trap, k) * 1e-9
            for k in ("density", "sn_left", "sn_right", "sp_left", "sp_right")
        },
    )
    _, local, _ = measured(Device(replace(p, interface_traps=(weak,))), INJECT)
    _, rows0, _ = measured(Device(replace(p, interface_traps=())), INJECT)
    for k in (1, 2):
        assert relative(local[:, k], rows0[:, k]) < 1e-6


def ac_errors(p, nodes):
    ref = Reservoirs(p)
    z = ref.solve(nodes)
    full = Device(p)
    bare = Device(replace(p, interface_traps=()))
    i = full.faces[0]
    section = slice(3 * i, 3 * i + 6)

    def ac(d):
        return LinearResponse(d, State(0, 0, variables(d, nodes), 0, d._identity))

    combined, background = ac(full), ac(bare)
    # Subtract identical cell storage, adjacent faces and dielectric coupling,
    # then restore only the bare thermionic face derivative.
    bare_local = np.column_stack(
        [
            measured(bare, nodes + 1e-24j * v.reshape(2, 3))[1].imag.ravel() / 1e-24
            for v in np.eye(6)
        ]
    )
    for frequency in (1, 1e4, 1e7):
        omega = 2 * np.pi * frequency
        net = combined.matrix(omega) - background.matrix(omega)
        actual = net.toarray()[section, section] / Q + bare_local
        expected = ref.dynamic(z, nodes, omega)
        yield [relative(actual[k::3], expected[k::3]) for k in range(3)]


@pytest.mark.parametrize("case", ("middle", "warm"))
@pytest.mark.parametrize("charge", ("acceptor", "donor"))
def test_dynamic_capture_matrix(case, charge):
    for errors in ac_errors(project(case, charge), INJECT):
        assert np.all(np.array(errors) < 1e-5)


class Junction(Reservoirs):
    """Solve for log densities and seven sheet variables with a dielectric Green function."""

    def __init__(self, p):
        super().__init__(p)
        m = self.m = p.cells_per_layer
        self.intrinsic = np.sqrt(self.zero.prod(axis=0))
        self.neutral = 0.5 * np.log(self.zero[1] / self.zero[0])
        # Coordinate proportional to the integral of reciprocal permittivity.
        distance = 2 * m / self.cap
        self.length = distance.sum()
        t = (np.arange(m) + 0.5) / m
        self.x = (
            np.r_[distance[0] * t, distance[0] + distance[1] * t, distance[0]]
            / self.length
        )
        right = self.x[:, None]
        self.green = self.length * (np.minimum(right, self.x) - right * self.x)
        self.width = 2 * self.half[:, None]
        self.dx = np.repeat(self.width, m, axis=1)
        self.dx[0, 0] /= 2
        self.dx[1, -1] /= 2

    def evaluate(self, v):
        # Two materials × two carriers × M cells. Applied voltage in thermal units.
        logs = v[:-8].reshape(2, 2, self.m)
        z = v[-8:-1]
        eta = v[-1]
        density = self.intrinsic[:, None, None] * np.exp(logs)
        inventory = density * self.width[:, None, :]
        filled = expit(z[6])
        sheet = self.fixed + self.count * (self.donor - filled)
        rho = Q * np.r_[(inventory[:, 1] - inventory[:, 0]).ravel(), sheet]
        dv = self.neutral[1] - self.neutral[0] + eta
        potential = self.neutral[0] + dv * self.x + self.green @ rho / self.vt
        u = potential[:-1].reshape(2, self.m)
        shifts = (
            self.neutral[:, None, None] - u[:, None, :] + SIGN[None, :, None] * logs
        )
        nodes = np.column_stack((u[[0, 1], [-1, 0]], shifts[[0, 1], :, [-1, 0]]))
        local, rows, _ = self.equations(z, nodes)
        arrival = -SIGN * rows[:, 1:]
        edges = np.stack(
            [np.r_[self.neutral[0], u[0]], np.r_[u[1], self.neutral[1] + eta]]
        )
        sample = (
            edges[:, 1:, None]
            + edges[:, :-1, None]
            + np.diff(edges)[:, :, None] * POINTS
        ) / 2
        integral = (
            np.exp(-SIGN[:, None, None] * sample[:, None])
            @ WEIGHTS
            * self.dx[:, None, :]
            / 2
        )
        activity = np.exp(SIGN[:, None] * shifts)
        extended = np.stack(
            [
                np.column_stack([np.ones(2), activity[0]]),
                np.column_stack([activity[1], np.exp(-SIGN * eta)]),
            ]
        )
        flow = (
            -(self.diff * self.zero).T[:, :, None]
            * np.diff(extended, axis=-1)
            / integral
        )
        source = -np.diff(
            np.stack(
                [
                    np.column_stack([flow[0], arrival[0]]),
                    np.column_stack([-arrival[1], flow[1]]),
                ]
            ),
            axis=-1,
        )
        residual = np.r_[source.ravel() / self.scale, local]
        storage = (
            np.r_[inventory.ravel(), np.zeros(6), self.count * filled] / self.scale
        )
        currents = Q * np.array([SIGN @ flow[0, :, 0], SIGN @ flow[1, :, -1]])
        displacement = self.vt * dv / self.length + np.array(
            [(1 - self.x) @ rho, -self.x @ rho]
        )
        return residual, storage, currents, displacement, nodes, u, density

    def solve_device(self, bias):
        eta = bias / self.vt
        size = 4 * self.m + 7
        # Use a trust region. An unbounded Newton step from uniform
        # populations can overflow the Boltzmann factors.
        sol = least_squares(
            lambda x: self.evaluate(np.r_[x, eta])[0],
            np.zeros(size),
            xtol=1e-13,
            ftol=1e-13,
            gtol=1e-13,
            bounds=(-20.0, 20.0),
        )
        assert sol.success and max(abs(sol.fun)) < 1e-9
        assert max(abs(sol.x)) < 20.0
        v = np.r_[sol.x, eta]

        def operator(x):
            residual, storage, current, charge = self.evaluate(x)[:4]
            return np.r_[residual, current, storage, charge]

        delta = 2e-4
        derivatives = np.column_stack(
            [
                (
                    operator(v - 2 * d)
                    - 8 * operator(v - d)
                    + 8 * operator(v + d)
                    - operator(v + 2 * d)
                )
                / (12 * delta)
                for d in delta * np.eye(size + 1)
            ]
        )
        static, dynamic = np.split(derivatives, 2)
        admittance = []
        for freq in FREQUENCIES:
            s = 2j * np.pi * freq
            system = static[:size] - s * dynamic[:size]
            response = np.linalg.solve(system[:, :size], -system[:, -1])
            terminal = static[size:] + s * dynamic[size:]
            admittance.append(terminal @ np.r_[response, 1] / self.vt)
        return v, np.array(admittance)


FREQUENCIES = (1, 1e4, 1e7)


def terminal_errors(p):
    bias = 0.030
    ref = Junction(p)
    v, expected = ref.solve_device(bias)
    _, _, dc, _, _, potential, density = ref.evaluate(v)
    device = Device(p)
    state = device.solve(bias, 0)
    components = {}
    n, h = device.fields(state.variables, components)[:2]
    currents = device.currents(state)[[0, -1]]
    ac = LinearResponse(device, state)
    points = [ac.terminals(freq) for freq in FREQUENCIES]
    actual = np.array([[x.left, x.right] for x in points])
    errors = {
        "potential": np.max(abs(state.variables[3:-3:3] - potential.ravel())),
        "density": np.max(
            abs(
                np.log(
                    np.stack([n[1:-1], h[1:-1]])
                    / density.transpose(1, 0, 2).reshape(2, -1)
                )
            )
        ),
        "occupation": abs(
            components["interface_occupation"][device.faces[0] + 1] - expit(v[-2])
        ),
        "dc": np.max(abs(currents - dc)) / (Q * ref.scale),
        "admittance": np.max(abs(actual / expected - 1)),
        "phase": np.max(abs(np.angle(actual / expected, deg=True))),
        "balance": max(np.max(abs(a[:, 0] / a[:, 1] - 1)) for a in (actual, expected)),
    }
    return errors, expected[:, 1]


@pytest.mark.parametrize("case", ("slow", "middle", "warm"))
@pytest.mark.parametrize("charge", ("acceptor", "donor"))
@pytest.mark.parametrize("cells", (3, 6))
def test_full_device(case, charge, cells):
    errors, _ = terminal_errors(replace(project(case, charge), cells_per_layer=cells))
    assert errors["admittance"] < 1e-6
    assert errors["phase"] < 1e-4
    for key in ("potential", "density", "occupation", "dc", "balance"):
        assert errors[key] < 1e-7
