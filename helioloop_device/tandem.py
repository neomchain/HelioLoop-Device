"""Optically cascaded 1D drift–diffusion cells with series or independent contacts."""

from dataclasses import dataclass, replace
from math import isfinite

import numpy as np
from scipy.optimize import brentq

from .analysis import LinearResponse, metrics
from .engine import Device
from .model import MATERIALS, Project, silicon
from .optics import standard_spectrum, trace


@dataclass(frozen=True)
class TandemResult:
    metrics: dict
    curve: np.ndarray | None
    subcells: tuple[np.ndarray, ...]
    submetrics: tuple[dict, ...]
    eqe: tuple[np.ndarray, ...]
    incident: float
    max_current_spread_A_cm2: float


def perovskite_silicon():
    """Illustrative homojunctions, step edges, no spectral renormalization."""
    per = replace(MATERIALS["Perovskite"], eg=1.73)
    top = Project(
        "Perovskite",
        (
            replace(per, name="n emitter", width_um=0.1, doping=1e17),
            replace(per, name="p base", width_um=0.5, doping=-1e16),
        ),
        spectrum=standard_spectrum(),
        mesh_grading=1.6,
    )
    return top, replace(silicon(), spectrum=())


def _check_curve(curve):
    if (
        curve.ndim != 2
        or curve.shape[1] != 2
        or len(curve) < 2
        or not np.isfinite(curve).all()
        or np.any(np.diff(curve, axis=0) <= 0)
    ):
        raise ValueError(
            "Series inversion requires strictly increasing voltage and signed current"
        )


def series_curve(curves, interconnect=0.0):
    """Exact series composition of monotone piecewise-linear signed J–V curves.

    All breakpoints in the common current domain are retained. No extrapolation.
    """
    curves = tuple(np.asarray(c, dtype=float) for c in curves)
    if len(curves) < 2 or not isfinite(interconnect) or interconnect < 0:
        raise ValueError(
            "Use at least two cells and a nonnegative interconnect resistance"
        )
    for curve in curves:
        _check_curve(curve)
    lo = max(c[0, 1] for c in curves)
    hi = min(c[-1, 1] for c in curves)
    if not lo < 0 <= hi:
        raise ValueError("No shared current interval covering open circuit")
    j = np.unique(np.concatenate([np.array([0.0]), *(c[:, 1] for c in curves)]))
    j = j[(j >= lo) & (j <= hi)]
    v = sum(np.interp(j, c[:, 1], c[:, 0]) for c in curves) + interconnect * j
    if v[0] > 0 or v[-1] <= 0:
        raise ValueError("Shared J–V interval does not bracket short and open circuit")
    result = np.column_stack((v, j))
    _check_curve(result)
    return result


class _Branch:
    """Maintain forward and reverse continuation independently for a subcell."""

    def __init__(self, device, points):
        self.device = device
        self.spread = 0.0
        self.zero = self.reverse_state = device.solve()
        v, j = self.record(self.zero)
        self.rows = [(v, j)]
        if j >= 0:
            raise ValueError(
                f"{device.project.name} must produce current under the transmitted spectrum"
            )
        eg = float(np.min(device.eg))
        step = min(0.06, eg / (points - 1))
        state = self.zero
        while j < 0:
            if state.internal_v > eg + 0.5:
                raise ValueError(f"{device.project.name} did not reach open circuit")
            state = device.solve(state.internal_v + step, previous=state)
            v, j = self.record(state)
            self.rows.append((v, j))
        if self.rows[0][0] < 0:
            # Terminal short circuit may be at a positive internal bias when Rs > 0.
            first = next(i for i, row in enumerate(self.rows) if row[0] >= 0)

            def voltage(bias):
                return device.terminal(device.solve(bias, previous=self.zero))[0]

            bias = brentq(voltage, 0.0, first * step, xtol=1e-12)
            self.zero = device.solve(bias, previous=self.zero)
            _, jsc_signed = self.record(self.zero)
            if self.rows[first][0] > 1e-11:
                self.rows.insert(first, (0.0, jsc_signed))

    def record(self, state):
        self.spread = max(self.spread, float(np.ptp(self.device.currents(state))))
        return self.device.terminal(state)

    def extend(self):
        state = self.reverse_state
        self.reverse_state = self.device.solve(state.internal_v - 0.06, previous=state)
        self.rows.insert(0, self.record(self.reverse_state))


def _match(branches, interconnect):
    # Extend only the cell(s) limiting the shared current interval. Each external
    # partner voltage is bounded above by Voc on a monotone generating branch.
    voc_sum = sum(metrics(b.rows, b.device.incident)["Voc_V"] for b in branches)
    while True:
        curves = [np.asarray(b.rows) for b in branches]
        for curve in curves:
            _check_curve(curve)
        lo = max(c[0, 1] for c in curves)
        v = sum(np.interp(lo, c[:, 1], c[:, 0]) for c in curves) + interconnect * lo
        if v <= 0:
            return series_curve(curves, interconnect)
        for branch in branches:
            if branch.rows[0][1] == lo:
                if branch.reverse_state.internal_v < -voc_sum:
                    raise ValueError(
                        "Unable to bracket stack short circuit in reverse bias"
                    )
                branch.extend()


def simulate_tandem(
    projects, *, terminals=2, points=61, interconnect=0.0, wavelengths=()
):
    """Split the first project's light sequentially and solve every subcell.

    Set terminals to 2 for series, or twice the number of cells for independent
    tracking. Interconnect is total extra area resistance (ohm cm²). EQE is per
    photon at the top of the stack at each subcell's illuminated short circuit.
    """
    projects = tuple(projects)
    if len(projects) < 2 or terminals not in (2, 2 * len(projects)):
        raise ValueError("Use 2 terminals or two independent terminals per subcell")
    if not isinstance(points, int) or points < 5:
        raise ValueError("Use at least five bias samples per volt of band gap")
    if (
        not isfinite(interconnect)
        or interconnect < 0
        or (terminals != 2 and interconnect)
    ):
        raise ValueError(
            "A nonnegative interconnect resistance applies only to series cells"
        )
    if any(p.generation_profile or p.rear_illumination for p in projects):
        raise ValueError(
            "Tandems require front illumination and spectral optical generation"
        )
    wavelengths = tuple(wavelengths)
    incident_spectrum = projects[0].spectrum
    throughput = np.ones(len(wavelengths))
    branches, eqe = [], []
    for p in projects:
        device = Device(replace(p, spectrum=incident_spectrum))
        if device.incident <= 0:
            raise ValueError(f"No illumination reaches {p.name}")
        incident_spectrum = trace(device).transmitted_spectrum
        b = _Branch(device, points)
        branches.append(b)
        if wavelengths:
            eqe.append(throughput * LinearResponse(device, b.zero).eqe(wavelengths))
            probe = tuple((wl, 1.0) for wl in wavelengths)
            throughput *= trace(device, probe).transmittance

    incident = branches[0].device.incident
    curve = _match(branches, interconnect) if terminals == 2 else None
    subcells = tuple(np.asarray(b.rows) for b in branches)
    submetrics = tuple(
        metrics(c, b.device.incident) for c, b in zip(subcells, branches)
    )
    total = sum(m["Pmp_W_cm2"] for m in submetrics)
    summary = (
        metrics(curve, incident)
        if terminals == 2
        else {"Pmp_W_cm2": total, "PCE_percent": 100 * total / incident}
    )
    summary["Jsc_spread_A_cm2"] = float(np.ptp([m["Jsc_A_cm2"] for m in submetrics]))
    if summary["Pmp_W_cm2"] > total + 1e-10:
        raise ArithmeticError("Series power exceeded the sum of independent maxima")
    return TandemResult(
        summary,
        curve,
        subcells,
        submetrics,
        tuple(eqe),
        incident,
        max(b.spread for b in branches),
    )
