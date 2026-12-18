"""Blocking ions and drift diffusion with optional electronic charge storage.

Time is in seconds, internal voltage in V and length in cm internally.
"""

import warnings
from dataclasses import dataclass, replace

import numpy as np
from scipy.sparse import bmat, coo_matrix, diags
from scipy.sparse.linalg import MatrixRankWarning, spsolve

from .engine import ConvergenceError, Device, Q, State, exprel
from .model import MATERIALS, Project, finite


@dataclass(frozen=True)
class Ion:
    layer: int
    charge: int
    density_cm3: float
    diffusivity_cm2_s: float

    def __post_init__(self):
        if type(self.layer) is not int or self.layer < 0:
            raise ValueError("Ion layer must be a nonnegative integer")
        if type(self.charge) is not int or self.charge == 0:
            raise ValueError("Ion charge must be a signed nonzero integer")
        for name in ("density_cm3", "diffusivity_cm2_s"):
            finite(getattr(self, name), name)
            if getattr(self, name) <= 0:
                raise ValueError(f"Positive {name} required")


class _Coupled:
    """Backward Euler on each species, with a sparse simultaneous Newton solve."""

    def __init__(self, d, species, electronic=False):
        self.d = d
        self.electronic = electronic
        self.ny = 3 * d.count
        if type(electronic) is not bool:
            raise ValueError("electronic must be a boolean")
        if electronic and (d.charged or d.multivalent or d.charged_interfaces):
            raise ValueError(
                "Electronic dynamics requires neutral recombination centres"
            )
        self.species = tuple(s if isinstance(s, Ion) else Ion(**s) for s in species)
        if not self.species and electronic:
            self.sites = []
            self.start = self.idx = np.array([], dtype=int)
            self.coupling = coo_matrix((self.ny, 0)).tocsc()
            return
        if not self.species or any(
            s.layer >= len(d.project.layers) for s in self.species
        ):
            raise ValueError(
                "Supply at least one species and use valid zero-based layer indices"
            )
        self.sites = [
            np.flatnonzero((d.owner == s.layer) & (d.width > 0)) for s in self.species
        ]
        size = np.array([len(idx) for idx in self.sites])
        self.start = np.r_[0, np.cumsum(size)[:-1]]
        self.idx = np.concatenate(self.sites)
        self.width = d.width[self.idx]
        charge = np.repeat([s.charge * s.density_cm3 for s in self.species], size)
        self.ion_charge = Q * charge
        m = len(self.idx)
        self.coupling = coo_matrix(
            (Q * charge * self.width, (3 * self.idx, np.arange(m))), shape=(self.ny, m)
        ).tocsc()
        # Internal faces only. The absence of a face at either layer end is
        # the zero-flux boundary condition, even when species share a layer.
        self.left = np.concatenate(
            [a + np.arange(n - 1) for a, n in zip(self.start, size)]
        )
        self.z = np.repeat([s.charge for s in self.species], size - 1)
        self.k = (
            np.repeat([s.diffusivity_cm2_s for s in self.species], size - 1)
            / d.dx[self.idx[self.left]]
        )
        edges = np.arange(len(self.left))
        self.gradient = coo_matrix(
            (
                np.tile([-1.0, 1.0], len(edges)),
                (
                    np.repeat(edges, 2),
                    np.column_stack([self.left, self.left + 1]).ravel(),
                ),
            ),
            shape=(len(edges), m),
        ).tocsc()
        self.potential = coo_matrix(
            (np.ones(m), (np.arange(m), 3 * self.idx)), shape=(m, self.ny)
        ).tocsc()
        self.mass = diags(self.width)
        self.total = np.add.reduceat(self.width, self.start)

    def check(self, c):
        if not self.species:
            return
        inventory = np.add.reduceat(c * self.width, self.start)
        if (
            not np.all(np.isfinite(c))
            or c.min() < 0
            or np.max(abs(inventory / self.total - 1)) > 1e-8
        ):
            raise ConvergenceError(
                "Ionic step violated positivity or conservation. Reduce max_step_s."
            )

    def total_current(self, state, previous, c, dt):
        """Device current sign, including displacement and internal ionic flux."""
        y = state.variables
        d = self.d
        current = d.currents(state)
        current += d.flux_factor * np.diff(y[::3] - previous.variables[::3]) / dt
        if self.species:
            w = self.z * (self.gradient @ (self.potential @ y))
            i = self.left
            flux = self.k * (c[i] / exprel(w) - c[i + 1] / exprel(-w))
            np.add.at(current, self.idx[i], -self.ion_charge[i] * flux)
        return current

    def equations(self, x, prev, dt, bias, generation, stored, derivatives):
        y, c = x[: self.ny], x[self.ny :]
        transport = self.d.residual(y, bias, generation) + self.coupling @ (c - 1)
        if derivatives:
            jac_e = self.d.jacobian(y, bias, generation)
        if self.electronic:
            # Interior continuity only. The zero-volume contacts have no storage.
            u, fn, fp = y.reshape(-1, 3).T
            n = np.exp(self.d.ln0 + u + fn)
            p = np.exp(self.d.lp0 - u - fp)
            factor = Q * self.d.width / dt
            transport[1::3] -= factor * (n - stored[0])
            transport[2::3] += factor * (p - stored[1])
            if derivatives:
                i = np.arange(self.d.count) * 3
                zn, zp = -factor * n, -factor * p
                jac_e = jac_e + coo_matrix(
                    (
                        np.r_[zn, zn, zp, zp],
                        (np.r_[i + 1, i + 1, i + 2, i + 2], np.r_[i, i + 1, i, i + 2]),
                    ),
                    shape=jac_e.shape,
                )
        if not self.species:
            return (transport, jac_e) if derivatives else transport
        L = self.left
        w = self.z * (self.gradient @ (self.potential @ y))
        b = 1 / exprel(w)
        r = 1 / exprel(-w)
        flux = self.k * (b * c[L] - r * c[L + 1])
        residual = np.r_[
            transport,
            self.width * (c - prev) - dt * (self.gradient.T @ flux),
        ]
        if not derivatives:
            return residual
        # Complex derivatives avoid cancellation at vanishing potential drop.
        wc = w + 1e-25j
        dflux = (
            self.k * self.z * (c[L] / exprel(wc) - c[L + 1] / exprel(-wc)).imag / 1e-25
        )
        f_c = coo_matrix(
            (
                np.r_[self.k * b, -self.k * r],
                (np.tile(np.arange(len(L)), 2), np.r_[L, L + 1]),
            ),
            shape=self.gradient.shape,
        )
        f_y = diags(dflux) @ self.gradient @ self.potential
        divergence = -dt * self.gradient.T
        jac = bmat(
            [
                [jac_e, self.coupling],
                [divergence @ f_y, self.mass + divergence @ f_c],
            ],
            format="csc",
        )
        return residual, jac

    def step(self, state, prev, dt, bias, light):
        d = self.d
        stored = d.fields(state.variables)[:2] if self.electronic else None
        # Electronic predictor at the previous ionic charge. Use the ordinary
        # light and bias continuation for large changes, especially from dark.
        if (not self.electronic and state.light != light) or abs(
            bias - state.internal_v
        ) > 0.06:
            original = d.fixed_charge
            charge = (self.coupling @ (prev - 1))[::3]
            d.fixed_charge = original + np.divide(
                charge, Q * d.width, out=np.zeros_like(charge), where=d.width > 0
            )
            try:
                state = d.solve(bias, light, state)
            finally:
                d.fixed_charge = original
        x = np.r_[state.variables, prev]
        args = (prev, dt, bias, d.generation * light, stored)
        tol = min(d.project.tolerance, 1e-9)
        for step in range(d.project.max_iterations):
            f, jac = self.equations(x, *args, True)
            scale = np.asarray(abs(jac).sum(axis=1)).ravel()
            if not np.all(np.isfinite(scale)) or scale.min() <= 0:
                raise ConvergenceError("Invalid coupled Jacobian")
            with warnings.catch_warnings():
                warnings.simplefilter("error", MatrixRankWarning)
                try:
                    delta = spsolve(diags(1 / scale) @ jac, -f / scale)
                except (MatrixRankWarning, RuntimeError) as exc:
                    raise ConvergenceError("Singular ion-electronic system") from exc
            size = np.max(abs(delta))
            if not np.isfinite(size):
                raise ConvergenceError("Nonfinite ion-electronic update")
            if size < tol and np.max(abs(f / scale)) < tol:
                # Apply the final small correction for conservative inventory.
                x += delta
                c = x[self.ny :]
                # Ion depletion can leave a round-off-sized negative residual.
                c[(c < 0) & (c >= -1e-14)] = 0
                self.check(c)
                return State(bias, light, x[: self.ny], step + 1, d._identity), c
            norm = np.linalg.norm(f / scale)
            delta *= min(1.0, 3.0 / max(np.max(abs(delta[: self.ny])), 1e-30))
            for factor in 0.5 ** np.arange(14):
                trial = x + factor * delta
                with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
                    score = np.linalg.norm(self.equations(trial, *args, False) / scale)
                if score < norm:
                    x = trial
                    break
            else:
                raise ConvergenceError(
                    "Ion-electronic line search failed. Reduce max_step_s."
                )
        raise ConvergenceError("Ion-electronic iteration limit. Reduce max_step_s.")


def simulate(
    project,
    times_s,
    biases,
    light,
    species=(),
    *,
    max_step_s=None,
    snapshots=None,
    electronic=False,
):
    """Return column arrays for a linearly interpolated voltage and light schedule.

    The first point starts with spatially uniform ions and an immobile
    compensating background. Repeat the initial voltage and light at a later
    time for preconditioning. By default J_A_cm2 is quasistatic conduction.
    electronic=True advances both carrier densities and reports total current
    at the right contact, using the last backward Euler substep at each sample.
    If supplied, append one depth-profile dictionary to snapshots per sample.
    """
    times = np.asarray(times_s, dtype=float)
    if (
        times.ndim != 1
        or len(times) < 2
        or not np.all(np.isfinite(times))
        or np.any(np.diff(times) <= 0)
    ):
        raise ValueError("Supply two or more strictly increasing finite times")
    biases = np.broadcast_to(np.asarray(biases, dtype=float), times.shape)
    lights = np.broadcast_to(np.asarray(light, dtype=float), times.shape)
    if (
        not np.all(np.isfinite(biases))
        or not np.all(np.isfinite(lights))
        or np.any(lights < 0)
    ):
        raise ValueError("Finite voltages and nonnegative finite illumination required")
    if max_step_s is not None and (not np.isfinite(max_step_s) or max_step_s <= 0):
        raise ValueError("max_step_s must be finite and positive")
    if project.method != "newton":
        raise ValueError("Choose Newton for ionic dynamics")
    d = Device(project)
    model = _Coupled(d, species, electronic)
    state = d.solve(biases[0], lights[0])
    c = np.ones(len(model.idx))
    rows = []
    for i, t in enumerate(times):
        if i:
            interval = t - times[i - 1]
            # Decimal grid points can differ by a few ulps after subtraction.
            ratio = interval / max_step_s if max_step_s else 1.0
            steps = max(1, int(np.ceil(ratio - 1e-12)))
            for j in range(1, steps + 1):
                f = j / steps
                bias = (1 - f) * biases[i - 1] + f * biases[i]
                power = (1 - f) * lights[i - 1] + f * lights[i]
                previous = state
                state, c = model.step(state, c, interval / steps, bias, power)
        conduction = d.currents(state)
        total = (
            model.total_current(state, previous, c, interval / steps)
            if electronic and i
            else conduction
        )
        current = total[-1] if electronic else float(np.mean(total))
        v = state.internal_v + project.series * current
        row = {
            "time_s": t,
            "internal_V": biases[i],
            "light": lights[i],
            "terminal_V": v,
            "J_A_cm2": current,
            "current_spread_A_cm2": np.ptp(total),
        }
        if electronic:
            row.update(
                right_conduction_A_cm2=conduction[-1],
                right_displacement_A_cm2=total[-1] - conduction[-1],
            )
        if snapshots is not None:
            profile = d.profile(state)[0]
            profile["ion_charge_cm3"] = np.zeros(d.count)
        for k, (s, sites, start) in enumerate(
            zip(model.species, model.sites, model.start), 1
        ):
            density = c[start : start + len(sites)] * s.density_cm3
            mass = d.width[sites] * density
            row[f"ion_{k}_cm2"] = mass.sum()
            row[f"ion_{k}_centroid_um"] = mass @ d.x[sites] * 1e4 / mass.sum()
            if snapshots is not None:
                profile[f"ion_{k}_cm3"] = np.zeros(d.count)
                profile[f"ion_{k}_cm3"][sites] = density
                profile["ion_charge_cm3"][sites] += s.charge * (density - s.density_cm3)
        if snapshots is not None:
            snapshots.append(profile)
        rows.append(row)
    return {key: np.array([row[key] for row in rows]) for key in rows[0]}


def example():
    """Illustrative perovskite n-i-p with blocking ions and a hold before scanning."""
    film = MATERIALS["Perovskite"]
    p = Project(
        "Ionic scan",
        (
            replace(film, name="n", width_um=0.1, doping=1e17),
            film,
            replace(film, name="p", width_um=0.1, doping=-1e17),
        ),
        cells_per_layer=12,
        mesh_grading=1.4,
    )
    kwargs = {
        "times_s": [0.0, *np.linspace(2.0, 10.0, 21).tolist()],
        "biases": [
            0.0,
            *np.linspace(0.0, 1.1, 11).tolist(),
            *np.linspace(0.99, 0.0, 10).tolist(),
        ],
        "light": 1.0,
        "species": [
            {"layer": 1, "charge": 1, "density_cm3": 2e15, "diffusivity_cm2_s": 2e-11}
        ],
        "max_step_s": 0.4,
    }
    return p, kwargs
