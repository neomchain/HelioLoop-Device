"""One-dimensional reference models. No production solver imports."""

import numpy as np
from scipy.constants import Boltzmann, epsilon_0
from scipy.constants import elementary_charge as Q
from scipy.linalg import expm
from scipy.optimize import root

L = 1e-4  # cm
N = 1e14  # cm^-3
D = 1e-9  # cm^2/s
EPS = 12 * epsilon_0 / 100
VT = 300 * Boltzmann / Q
NI = 1e18 * np.exp(-1.16 / (2 * VT))
DEBYE = np.sqrt(EPS * VT / (Q * N))


def insulating(frequency):
    """Continuum complex Y in S/cm² and ionic centroid in µm/V, zero bias."""
    s = 2j * np.pi * np.asarray(frequency)
    rate = s * DEBYE**2 / D
    z = L / (2 * DEBYE) * np.sqrt(1 + rate)
    # Re(z) > 0. The decaying exponential also works at very high frequency.
    decay = np.exp(-2 * z)
    block = (1 - decay) / (z * (1 + decay))
    extra = EPS / L * (1 - block) / (rate + block)
    return s * (EPS / L + extra), -1e4 * extra / (Q * N)


def resistance(phi, charge, distance):
    """Exact integral of exp(z phi) along each piecewise-linear segment."""
    a = charge * phi
    half = np.diff(a) / 2
    factor = np.ones_like(half)
    np.divide(np.sinh(half), half, out=factor, where=half != 0)
    return distance * np.exp((a[1:] + a[:-1]) / 2) * factor


class Slab:
    """Mixed film with algebraically eliminated field and conserved inventory.

    Use normalized cell densities as ODE variables. The outputs are the right
    electronic current density, right electrode charge and ionic centroid.
    """

    def __init__(self, cells, bias):
        self.m = cells
        self.x = (np.arange(cells) + 0.5) / cells
        self.dx = np.diff(np.r_[0, self.x, 1])
        a = self.x[:, None]
        self.green = (L / DEBYE) ** 2 * (np.minimum(a, self.x) - a * self.x) / cells
        self.v = bias
        self.y0 = self.stationary()
        # Differentiate the ODE in density space, including the explicit drive.
        full = np.r_[self.y0, self.v]
        deriv = np.column_stack(
            [self.outputs(full + 1e-24j * e).imag / 1e-24 for e in np.eye(len(full))]
        )
        self.a = deriv[:-3, :-1]
        self.b = deriv[:-3, -1]
        self.c = deriv[-3:, :-1]
        self.d = deriv[-3:, -1]

    def stationary(self):
        v = self.v / VT

        def carriers(u, charge):
            cumulative = np.cumsum(resistance(np.r_[0, u, v], charge, self.dx))
            activity = 1 + np.expm1(charge * v) * cumulative[:-1] / cumulative[-1]
            return activity * np.exp(-charge * u)

        def densities(u):
            c = np.exp(-u)
            return carriers(u, -1), carriers(u, 1), c / np.mean(c)

        def residual(u):
            n, p, c = densities(u)
            return u - self.x * v - self.green @ ((NI / N) * (p - n) + c - 1)

        solution = root(residual, self.x * v, tol=1e-11)
        if not solution.success or np.max(abs(residual(solution.x))) > 1e-11:
            raise ArithmeticError("Mixed DC potential did not converge")
        n, p, c = densities(solution.x)
        return np.r_[n, p, c[:-1]]

    def outputs(self, values):
        n, p, partial = np.split(values[:-1], [self.m, 2 * self.m])
        voltage = values[-1]
        c = np.r_[partial, self.m - np.sum(partial)]
        rho = NI / N * (p - n) + c - 1
        phi = np.r_[0, self.x * voltage / VT + self.green @ rho, voltage / VT]

        def particle_flux(concentration, z, diffusivity, u, dx):
            activity = concentration * np.exp(z * u)
            return -(diffusivity / L**2) * np.diff(activity) / resistance(u, z, dx)

        fn = particle_flux(np.r_[1, n, 1], -1, 0.1 * VT, phi, self.dx)
        fp = particle_flux(np.r_[1, p, 1], 1, 0.04 * VT, phi, self.dx)
        fc = particle_flux(c, 1, D, phi[1:-1], self.dx[1:-1])
        rate = -self.m * np.r_[np.diff(fn), np.diff(fp), np.diff(np.r_[0, fc])]
        current = Q * L * NI * (fn[-1] - fp[-1])
        surface = EPS / L * voltage - Q * N * L * (self.x @ rho) / self.m
        centroid = 1e4 * L * (self.x @ c) / self.m
        return np.r_[rate, current, surface, centroid]

    def response(self, frequency):
        s = 2j * np.pi * frequency
        y = np.linalg.solve(s * np.eye(len(self.b)) - self.a, self.b)
        current, surface, centroid = self.c @ y + self.d
        return current + s * surface, centroid

    def poles(self):
        return np.linalg.eigvals(self.a)

    def continuous(self, frequency, cycles):
        """Integrate each first harmonic using the linear propagator, no time grid."""
        s = 2j * np.pi * frequency
        period = 1 / frequency
        matrix = s * np.eye(len(self.b)) - self.a
        periodic = np.linalg.solve(matrix, self.b)
        # Sine forcing starts from the DC state, without the periodic lag.
        correction = -periodic.imag
        step = expm(period * self.a)
        phasor = np.asarray(self.response(frequency))
        values = []
        for _ in range(cycles):
            end = step @ correction
            # Integral of exp((A-sI)t) over a period. The displacement
            # derivative adds the boundary term through integration by parts.
            moment = np.linalg.solve(matrix, correction - end)
            current, charge, centroid = self.c @ moment
            current += self.c[1] @ (end - correction) + s * charge
            values.append(phasor + 2j / period * np.array([current, centroid]))
            correction = end
        return np.array(values)

    def transient(self, steps, frequency, cycles):
        """Unit sinusoid about the conditioned DC point, backward Euler."""
        dt = 1 / (steps * frequency)
        update = np.linalg.inv(np.eye(len(self.b)) - dt * self.a)
        pole = max(abs(np.linalg.eigvals(update))) ** steps
        state = np.zeros_like(self.b)
        previous = 0.0
        points = []
        for k in range(1, cycles * steps + 1):
            v = np.sin(2 * np.pi * k / steps)
            state = update @ (state + dt * v * self.b)
            current, surface, centroid = self.c @ state + self.d * v
            points.append([current + (surface - previous) / dt, centroid])
            previous = surface
        return np.array(points), pole
