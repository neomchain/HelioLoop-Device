"""Thermally averaged 1D WKB exchange across a specified thin barrier."""

from dataclasses import dataclass, replace
from math import exp, sqrt, isfinite
from functools import lru_cache
import numpy as np
from scipy.constants import elementary_charge, electron_mass, hbar
from scipy.integrate import quad


@dataclass(frozen=True)
class Barrier:
    """Fixed extra potential along a path, piecewise linear in (nm,eV).

    channel is left_contact, right_contact, intraband, capture_left or
    capture_right. Index is zero-based for internal boundaries.
    """

    channel: str
    carrier: str
    mass_ratio: float
    profile: tuple
    interface: int = 0

    def __post_init__(self):
        if self.channel not in (
            "left_contact",
            "right_contact",
            "intraband",
            "capture_left",
            "capture_right",
        ):
            raise ValueError("Invalid barrier channel")
        if (
            self.carrier not in ("n", "p")
            or type(self.interface) is not int
            or self.interface < 0
        ):
            raise ValueError("Use n or p and a zero-based interface")
        if self.channel.endswith("contact") and self.interface:
            raise ValueError("Contact paths have no interface index")
        if not isfinite(self.mass_ratio) or self.mass_ratio <= 0:
            raise ValueError("A positive effective mass ratio is required")
        rows = tuple(map(tuple, self.profile))
        if len(rows) < 2 or rows[0][0] != 0:
            raise ValueError(
                "A barrier starts at zero and requires at least two points"
            )
        prior = -1.0
        for x, e in rows:
            if not isfinite(x) or not isfinite(e) or x <= prior or e < 0:
                raise ValueError(
                    "Use increasing positions and nonnegative finite energies"
                )
            prior = x
        object.__setattr__(self, "profile", rows)

    def tilted(self, field_v_cm):
        """Add a constant field along +x, relative to the higher reservoir edge."""
        if not isfinite(field_v_cm):
            raise ValueError("A finite path field is required")
        slope = (1 if self.carrier == "n" else -1) * field_v_cm * 1.0e-7
        shift = max(0.0, slope * self.profile[-1][0])
        raw = [(x, u + slope * x - shift) for x, u in self.profile]
        points = []
        for i, (x, v) in enumerate(raw):
            if i:
                a, u = raw[i - 1]
                if u * v < 0:
                    crossing = a + (x - a) * u / (u - v)
                    if a < crossing < x:
                        points.append((crossing, 0.0))
            points.append((x, max(0.0, v)))
        return replace(self, profile=tuple(points))

    def transmission(self, energy_ev):
        """WKB exponential, excluding wave matching and interference."""
        if not isfinite(energy_ev) or energy_ev < 0:
            raise ValueError("Invalid normal kinetic energy")
        area = 0.0
        for (x, u), (y, v) in zip(self.profile, self.profile[1:]):
            a, b = max(0.0, u - energy_ev), max(0.0, v - energy_ev)
            if not (a or b):
                continue
            # Integrate sqrt(max(V-E,0)) without subtracting close powers.
            r, s = sqrt(a), sqrt(b)
            length = y - x
            if min(u, v) < energy_ev:
                length *= max(a, b) / abs(u - v)
            area += length * (2 / 3) * (a + b + r * s) / (r + s)
        return exp(
            -2e-9
            * sqrt(2 * electron_mass * self.mass_ratio * elementary_charge)
            * area
            / hbar
        )

    @lru_cache(maxsize=512)
    def components(self, vt):
        """Sub-barrier and over-barrier fractions of incident Maxwell flux."""
        if not isfinite(vt) or vt <= 0:
            raise ValueError("Positive thermal voltage required")
        knots = sorted(set([0.0] + [u / vt for _, u in self.profile]))
        above = exp(-knots[-1])
        # Split at all turning points and at thermal intervals for high barriers.
        cutoff = min(740.0, knots[-1])
        points = sorted(
            set(
                [min(cutoff, k) for k in knots]
                + [float(z) for z in np.arange(4, cutoff, 4)]
            )
        )
        below = 0.0
        for a, b in zip(points, points[1:]):
            if a > 740:
                break
            # t=b-s² resolves the square root at a barrier maximum.
            below += quad(
                lambda s: (
                    2
                    * s
                    * exp(s * s - b)
                    * self.transmission(max(0.0, (b - s * s) * vt))
                ),
                0.0,
                sqrt(b - a),
                epsabs=1e-300,
                epsrel=1e-10,
            )[0]
        if not 0 < below + above <= 1 + 1e-10:
            raise ArithmeticError("Barrier transmission out of numerical range")
        return below, above


def transport(project, vt):
    """Fold reciprocal transmission into both directions of each exchange path."""
    modified = {}
    used = set()
    for path in project.barriers:
        key = (path.channel, path.carrier, path.interface)
        if key in used:
            raise ValueError("Duplicate barrier path")
        used.add(key)
        i, j = path.interface, int(path.carrier == "p")
        factor = sum(path.components(vt))
        channel = path.channel
        if channel.endswith("contact"):
            speeds = modified.setdefault(channel, list(getattr(project, channel)))
            if speeds[j] is None or not speeds[j]:
                raise ValueError(
                    "Contact tunneling needs a finite positive bare exchange speed"
                )
            speeds[j] *= factor
        elif channel == "intraband":
            speeds = modified.setdefault("thermionic", list(project.thermionic))
            if i >= len(speeds):
                raise ValueError(
                    "Intraband barrier requires explicit bare interface speeds"
                )
            values = list(speeds[i])
            values[j] *= factor
            speeds[i] = tuple(values)
        else:
            traps = modified.setdefault(
                "interface_traps", list(project.interface_traps)
            )
            if i >= len(traps):
                raise ValueError("Capture barrier requires an interface trap")
            k = "s" + path.carrier + "_" + channel.split("_")[1]
            speed = getattr(traps[i], k)
            if speed <= 0:
                raise ValueError("Supply positive bare capture speed")
            traps[i] = replace(traps[i], **{k: speed * factor})
    return replace(project, barriers=(), **{k: tuple(v) for k, v in modified.items()})


def field_emission(
    project, bias_V=0.0, light=1.0, *, tolerance=1.0e-8, max_iterations=50
):
    """DC iteration of exchange rates with the local electrostatic face field.

    Returns a Device and State at the converged field, plus path diagnostics.
    Recompute at each bias. Subsequent solves on this Device freeze the barrier.
    """
    from .engine import Device, State, ConvergenceError

    if not project.barriers:
        raise ValueError("Specify an extra barrier on at least one exchange path")
    if not 0 < tolerance < 1 or type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("Invalid field iteration controls")
    d = Device(project)
    state = d.solve(bias_V, light)
    indices = []
    for path in project.barriers:
        if path.channel.endswith("contact"):
            indices.append(0 if path.channel == "left_contact" else -1)
        else:
            indices.append(d.faces[path.interface])

    def transmission(paths):
        return np.array([sum(path.components(d.vt)) for path in paths])

    current = transmission(project.barriers)
    for i in range(1, max_iterations + 1):
        fields = -d.vt * np.diff(state.variables[::3])[indices] / d.dx[indices]
        updated = tuple(
            path.tilted(float(field)) for path, field in zip(project.barriers, fields)
        )
        target = transmission(updated)
        error = float(np.max(abs(np.log(target) - np.log(current))))
        if error < tolerance:
            return (
                d,
                state,
                dict(
                    iterations=i,
                    max_log_transmission_change=error,
                    field_V_cm=fields,
                    transmission=current,
                ),
            )
        d = Device(replace(project, barriers=updated))
        y, it = d._solve(bias_V, light * d.generation, state.variables)
        state = State(bias_V, light, y, it, d._identity)
        current = target
    raise ConvergenceError("Field-dependent barrier iteration did not converge")
