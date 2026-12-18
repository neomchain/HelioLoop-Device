"""Stationary impurity photovoltaic response to a separate subgap beam."""

from dataclasses import replace
import numpy as np
from .engine import Device, State, ConvergenceError, HC, Q
from .model import Trap


def photoionization(
    project,
    layer,
    level,
    beam,
    bias_V=0.0,
    light=1.0,
    *,
    tolerance=1.0e-9,
    max_iterations=100,
):
    """Illuminate one charged SRH species with a single-pass subgap beam.

    Rows specify nm, incident photons/cm²/s, occupied-to-conduction and
    valence-to-empty cross sections in cm². The beam enters at the left
    boundary of the selected layer. The ordinary illumination is separate.
    """
    if type(layer) is not int or not 0 <= layer < len(project.layers):
        raise ValueError("Select an existing layer")
    t = level if isinstance(level, Trap) else Trap(**level)
    if not t.density or t.distribution != "single":
        raise ValueError("Specify a discrete charged impurity")
    rows = np.asarray(beam, dtype=float)
    if (
        rows.ndim != 2
        or rows.shape[1] != 4
        or len(rows) == 0
        or not np.isfinite(rows).all()
        or np.any(rows < 0)
        or np.any(rows[:, 0] <= 0)
    ):
        raise ValueError(
            "Use positive wavelengths and finite nonnegative fluxes and cross sections"
        )
    if not 0 < tolerance < 1 or type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("Invalid optical iteration controls")
    wl, flux, sn, sp = rows.T
    layers = list(project.layers)
    base = layers[layer]
    index = len(base.traps) + 1
    layers[layer] = replace(base, traps=base.traps + (t,))
    d = Device(replace(project, layers=tuple(layers)))
    # Select the added level after any thermal lifetime scaling by Device.
    mask, trap = next(
        (m, t)
        for (m, t), (k, _) in zip(d.traps, d.trap_groups)
        if k == index and d.owner[m][0] == layer
    )
    cells = np.flatnonzero(mask & (d.width > 0))
    active = d.width[mask] > 0
    density = trap.density * d.trap_scale[cells]
    gap = d.eg[cells, None]
    above_v = d.vt * np.log(d.nv[cells] / d.ni[cells]) + trap.offset_ev
    energy = HC / (Q * wl)
    if np.any((above_v <= 0) | (above_v >= gap[:, 0])) or np.any(energy >= gap):
        raise ValueError(
            "Require in-gap level and subgap photons throughout the target layer"
        )
    # Impose local energetic thresholds, including in a graded layer.
    cross_n = sn * (energy >= gap - above_v[:, None])
    cross_p = sp * (energy >= above_v[:, None])
    state = d.solve(bias_V, light)
    key = f"trap_{index}_occupation"

    def occupancy():
        detail = {}
        d.fields(state.variables, detail)
        return detail[key][cells]

    f = occupancy()
    for iteration in range(1, max_iterations + 1):
        alpha = density[:, None] * (f[:, None] * cross_n + (1 - f[:, None]) * cross_p)
        depth = d.width[cells, None] * alpha
        cumulative = np.cumsum(depth, axis=0)
        incident = np.exp(-np.vstack([np.zeros_like(wl), cumulative[:-1]])) * flux
        mean = incident * np.divide(
            -np.expm1(-depth), depth, out=np.ones_like(depth), where=depth > 0
        )
        rates = np.zeros((2, mask.sum()))
        rates[0, active] = (mean * cross_n).sum(axis=1)
        rates[1, active] = (mean * cross_p).sum(axis=1)
        d._photo_rates[id(trap)] = rates
        y, it = d._solve(bias_V, d.generation * light, state.variables)
        state = State(bias_V, light, y, it, d._identity)
        updated = occupancy()
        error = float(np.max(abs(f - updated)))
        if error <= tolerance:
            break
        f = updated
    else:
        raise ConvergenceError("Subgap beam and impurity occupation did not converge")
    transmitted = flux * np.exp(-cumulative[-1])
    electrons = updated * density * rates[0, active]
    holes = (1 - updated) * density * rates[1, active]
    absorbed = (electrons + holes) @ d.width[cells]
    residual = float(abs(absorbed - np.sum(flux - transmitted)) / max(flux.sum(), 1.0))
    if residual > max(1e-12, 10 * tolerance):
        raise ConvergenceError("Optical defect photon balance did not converge")
    v, current = d.terminal(state)
    summary = dict(
        terminal_V=v,
        J_A_cm2=current,
        iterations=iteration,
        incident_W_cm2=d.incident * light + np.sum(HC * flux / wl),
        max_current_spread_A_cm2=np.ptp(d.currents(state)),
        occupation_change=error,
        photon_balance_relative=residual,
    )
    tables = dict(
        impurity=dict(
            depth_um=d.x[cells] * 1.0e4,
            occupation=updated,
            conduction_excitation_cm3_s=electrons,
            valence_excitation_cm3_s=holes,
        ),
        probe=dict(
            wavelength_nm=wl, incident_cm2_s=flux, transmitted_cm2_s=transmitted
        ),
        nodes=d.profile(state)[0],
    )
    return summary, tables
