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
    """Illuminate discrete charged SRH species with a shared subgap beam.

    Rows specify nm, incident photons/cm²/s, occupied-to-conduction and
    valence-to-empty cross sections in cm² for each level, in order.
    The beam enters at the left
    boundary of the selected layer. The ordinary illumination is separate.
    """
    if type(layer) is not int or not 0 <= layer < len(project.layers):
        raise ValueError("Select an existing layer")
    levels = level if isinstance(level, (tuple, list)) else [level]
    if not levels or not all(isinstance(t, (Trap, dict)) for t in levels):
        raise ValueError("Specify one or more charged impurity levels")
    # Each added trap needs a distinct identity even when a user reuses a
    # discrete level from another layer or specifies two identical centers.
    levels = tuple(replace(t) if isinstance(t, Trap) else Trap(**t) for t in levels)
    if any(not t.density or t.distribution != "single" for t in levels):
        raise ValueError("Specify discrete charged impurities")
    rows = np.asarray(beam, dtype=float)
    if (
        rows.ndim != 2
        or rows.shape[1] != 2 + 2 * len(levels)
        or len(rows) == 0
        or not np.isfinite(rows).all()
        or np.any(rows < 0)
        or np.any(rows[:, 0] <= 0)
    ):
        raise ValueError(
            "Use positive wavelengths, finite nonnegative fluxes and one pair of cross sections per level"
        )
    if not 0 < tolerance < 1 or type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("Invalid optical iteration controls")
    wl, flux = rows[:, :2].T
    sn, sp = rows[:, 2::2].T, rows[:, 3::2].T
    layers = list(project.layers)
    base = layers[layer]
    index = len(base.traps) + 1
    layers[layer] = replace(base, traps=base.traps + levels)
    d = Device(replace(project, layers=tuple(layers)))
    # Select the added levels after any thermal lifetime scaling by Device.
    mask = d.owner == layer
    traps = [
        t
        for (m, t), (k, _) in zip(d.traps, d.trap_groups)
        if k >= index and d.owner[m][0] == layer
    ]
    cells = np.flatnonzero(mask & (d.width > 0))
    active = d.width[mask] > 0
    density = np.array([t.density * d.site_scale(t, cells) for t in traps])
    gap = d.eg[cells]
    intrinsic = d.vt * np.log(d.nv[cells] / d.ni[cells])
    above_v = intrinsic + np.array([t.offset_ev for t in traps])[:, None]
    energy = HC / (Q * wl)
    if np.any((above_v <= 0) | (above_v >= gap)) or np.any(energy >= gap[:, None]):
        raise ValueError(
            "Require in-gap level and subgap photons throughout the target layer"
        )
    # Impose local energetic thresholds, including in a graded layer.
    # Arrays are species x cells x wavelengths. Photons traverse the sum of
    # all local absorption coefficients, with no arbitrary ordering of traps.
    cross_n = sn[:, None, :] * (energy >= (gap - above_v)[:, :, None])
    cross_p = sp[:, None, :] * (energy >= above_v[:, :, None])
    state = d.solve(bias_V, light)

    def occupancy():
        detail = {}
        d.fields(state.variables, detail)
        return np.array(
            [detail[f"trap_{index + j}_occupation"][cells] for j in range(len(traps))]
        )

    def absorption(occupied):
        return np.sum(
            density[:, :, None]
            * (occupied[:, :, None] * cross_n + (1 - occupied[:, :, None]) * cross_p),
            axis=0,
        )

    f = occupancy()
    for iteration in range(1, max_iterations + 1):
        alpha = absorption(f)
        depth = d.width[cells, None] * alpha
        cumulative = np.cumsum(depth, axis=0)
        incident = np.exp(-np.vstack([np.zeros_like(wl), cumulative[:-1]])) * flux
        mean = incident * np.divide(
            -np.expm1(-depth), depth, out=np.ones_like(depth), where=depth > 0
        )
        electron_rates = (mean * cross_n).sum(axis=2)
        hole_rates = (mean * cross_p).sum(axis=2)
        for j, trap in enumerate(traps):
            rates = np.zeros((2, mask.sum()))
            rates[0, active] = electron_rates[j]
            rates[1, active] = hole_rates[j]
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
    electrons = updated * density * electron_rates
    holes = (1 - updated) * density * hole_rates
    absorbed = d.width[cells] @ (absorption(updated) * mean)
    lost = flux * -np.expm1(-cumulative[-1])
    residual = float(abs(absorbed.sum() - lost.sum()) / max(flux.sum(), 1.0))
    spectral = np.divide(
        abs(absorbed - lost), flux, out=np.zeros_like(flux), where=flux > 0
    )
    if max(residual, spectral.max()) > max(1e-12, 10 * tolerance):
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
        worst_spectral_balance_relative=float(spectral.max()),
    )
    tables = dict(
        probe=dict(
            wavelength_nm=wl,
            incident_cm2_s=flux,
            transmitted_cm2_s=transmitted,
            absorbed_cm2_s=absorbed,
            balance_relative=spectral,
        ),
        nodes=d.profile(state)[0],
    )
    for j in range(len(traps)):
        tables["impurity" if len(traps) == 1 else f"impurity_{j + 1}"] = dict(
            depth_um=d.x[cells] * 1.0e4,
            density_cm3=density[j],
            occupation=updated[j],
            conduction_excitation_cm3_s=electrons[j],
            valence_excitation_cm3_s=holes[j],
        )
    return summary, tables
