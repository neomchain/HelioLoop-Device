"""Small signals around a stationary solution with conserved blocking species."""

import warnings
import numpy as np
from scipy.sparse import bmat, coo_matrix, diags, eye
from scipy.sparse.linalg import MatrixRankWarning, spsolve

from .analysis import LinearResponse
from .engine import Device, ConvergenceError, State, exprel
from .transient import _Coupled


def _solve(matrix, rhs):
    scale = np.asarray(abs(matrix).sum(axis=1)).ravel()
    if not np.all(np.isfinite(scale)) or np.any(scale <= 0):
        raise ConvergenceError("Ill-conditioned ionic equations")
    with warnings.catch_warnings():
        warnings.simplefilter("error", MatrixRankWarning)
        try:
            x = spsolve((diags(1 / scale) @ matrix).tocsc(), rhs / scale)
        except (RuntimeError, MatrixRankWarning) as exc:
            raise ConvergenceError("Singular ionic impedance system") from exc
    if not np.all(np.isfinite(x)):
        raise ConvergenceError("Nonfinite ionic response")
    return x


class IonicResponse:
    """Blocking species with a fixed compensating background and conserved totals.

    DC equilibrates the ions at the stated internal voltage and constant light.
    Frequencies in Hz. The reported admittance includes series and shunt terms.
    """

    def __init__(self, project, species, bias=0.0, light=0.0):
        d = self.device = Device(project)
        m = self.ions = _Coupled(d, species)
        state = d.solve(bias, light)
        y = state.variables.copy()
        self.sign = np.repeat([s.charge for s in m.species], [len(t) for t in m.sites])
        index = np.repeat(np.arange(len(m.sites)), [len(t) for t in m.sites])
        n = len(index)
        group = coo_matrix(
            (np.ones(n), (np.arange(n), index)), shape=(n, len(m.sites))
        ).tocsc()
        self.inventory = group.T @ diags(m.width / m.total[index])
        generation = light * d.generation

        def distribution(trial):
            # Each species has its own conserved chemical potential.
            arg = -self.sign * (m.potential @ trial)
            c = np.exp(arg - np.maximum.reduceat(arg, m.start)[index])
            return c / (self.inventory @ c)[index]

        def residual(trial):
            return d.residual(trial, bias, generation) + m.coupling @ (
                distribution(trial) - 1
            )

        for count in range(project.max_iterations):
            c = distribution(y)
            # Include one chemical potential per species to preserve a sparse
            # Jacobian for the derivative of the normalized Boltzmann weights.
            a = d.jacobian(y, bias, generation)
            system = bmat(
                [
                    [a, m.coupling, None],
                    [diags(c * self.sign) @ m.potential, eye(n), -diags(c) @ group],
                    [None, self.inventory, None],
                ],
                format="csc",
            )
            r = residual(y)
            dy = _solve(system, np.r_[-r, np.zeros(n + len(m.species))])[: m.ny]
            if np.max(abs(dy)) < min(1.0e-9, project.tolerance):
                y += dy
                break
            scale = np.asarray(abs(a).sum(axis=1)).ravel()
            norm = np.linalg.norm(r / scale)
            dy *= min(1.0, 3.0 / np.max(abs(dy)))
            for step in 0.5 ** np.arange(18):
                trial = y + step * dy
                if np.linalg.norm(residual(trial) / scale) < norm:
                    y = trial
                    break
            else:
                raise ConvergenceError("Stationary ion line search failed")
        else:
            raise ConvergenceError("Stationary ion iteration limit")
        self.concentration = distribution(y)
        m.check(self.concentration)
        self.state = State(bias, light, y, count + 1, d._identity)
        self.ac = LinearResponse(d, self.state)
        self.terminal_V = d.terminal(self.state)[0]
        # Linearize the SG ion flux at zero net flux. The two opposing
        # one-way fluxes are equal. No time differencing or fitted circuit.
        w = m.z * (m.gradient @ (m.potential @ y))
        left = m.k / exprel(w)
        right = m.k / exprel(-w)
        pair_flux = left * self.concentration[m.left]
        self.force = m.gradient.T @ diags(pair_flux * m.z) @ m.gradient @ m.potential
        edges = np.arange(len(left))
        diff = coo_matrix(
            (np.r_[-left, right], (np.tile(edges, 2), np.r_[m.left, m.left + 1])),
            shape=m.gradient.shape,
        )
        self.relaxation = m.gradient.T @ diff
        # Replace one redundant species balance by its total inventory.
        # Drop the row at the largest population to avoid tiny pivots.
        anchors = [
            s + int(np.argmax(self.concentration[s : s + len(sites)]))
            for s, sites in zip(m.start, m.sites)
        ]
        self.rows = np.delete(np.arange(n), anchors)

    def response(self, frequency):
        if not np.isfinite(frequency) or frequency < 0:
            raise ValueError("Use a nonnegative frequency in Hz")
        m, d, ac = self.ions, self.device, self.ac
        omega = 2 * np.pi * frequency
        a = ac.matrix(omega)
        dynamic = self.relaxation + 1j * omega * m.mass
        matrix = bmat(
            [
                [a, m.coupling],
                [self.force[self.rows], dynamic[self.rows]],
                [None, self.inventory],
            ],
            format="csc",
        )

        # Solve once per grounded measuring terminal. This also yields an
        # independent current-continuity diagnostic without contact cancellation.
        def side(k):
            rhs = np.zeros(matrix.shape[0])
            sign = 1 if k else -1
            other = d.exchange.left_contact if k else d.exchange.right_contact
            offset = 0 if k else m.ny - 3
            rhs[offset : offset + 3] = (
                sign
                * np.array([-1.0, float(other[0] is None), float(other[1] is None)])
                / d.vt
            )
            sol = _solve(matrix, rhs)
            y = sol[: m.ny]
            face = -1 if k else 0
            local = y[-6:] if k else y[:6]
            j = ac.contact_gradients[k] @ local
            return sum(j) + 1j * omega * d.flux_factor[face] * (
                local[3] - local[0]
            ), sol[m.ny :]

        left, _ = side(0)
        right, dc = side(1)
        total = right + d.project.shunt_conductance
        factor = 1 / (1 + d.project.series * total)
        return total * factor, dc * factor, float(abs((right - left) * factor))

    def admittance(self, frequency):
        return self.response(frequency)[0]


def ionic_admittance(project, species, frequencies, bias=0.0, light=0.0):
    """Tabulate internal DC bias, external Y, Z, and parallel capacitance."""
    freq = np.asarray(frequencies, float)
    if (
        freq.ndim != 1
        or not len(freq)
        or np.any(~np.isfinite(freq))
        or np.any(freq <= 0)
    ):
        raise ValueError("Specify positive frequencies")
    problem = IonicResponse(project, species, bias, light)
    rows = []
    for f in freq:
        y, dc, error = problem.response(f)
        if not np.isfinite(y) or y == 0:
            raise ArithmeticError("Cannot form a finite complex impedance")
        z = 1 / y
        rows.append(
            (
                f,
                y.imag / (2 * np.pi * f),
                y.real,
                y.imag,
                z.real,
                z.imag,
                error,
                np.max(abs(problem.inventory @ dc)),
                bias,
                problem.terminal_V,
            )
        )
    return dict(
        zip(
            (
                "frequency_Hz",
                "C_F_cm2",
                "G_S_cm2",
                "B_S_cm2",
                "Z_real_ohm_cm2",
                "Z_imag_ohm_cm2",
                "terminal_error_S_cm2",
                "ion_inventory_error_per_V",
                "internal_V",
                "terminal_V",
            ),
            np.array(rows).T,
        )
    )
