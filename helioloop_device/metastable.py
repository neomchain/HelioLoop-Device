"""Two-configuration structural kinetics with quasi-steady electrical feedback."""

from dataclasses import dataclass, replace
from math import exp, expm1, isfinite
import numpy as np

from .engine import Device
from .model import Trap


@dataclass(frozen=True)
class Channel:
    """Arrhenius attempt rate multiplied by local carrier activity powers."""

    attempt_s: float
    activation_eV: float
    electrons: int = 0
    holes: int = 0

    def __post_init__(self):
        for x in (self.attempt_s, self.activation_eV):
            if not isfinite(x) or x < 0:
                raise ValueError(
                    "Supply nonnegative attempt frequency and activation energy"
                )
        for x in (self.electrons, self.holes):
            if type(x) is not int or not 0 <= x <= 2:
                raise ValueError("Carrier order must be zero, one or two")

    def rate(self, d, sites, n, p, trap=None):
        local = (n[sites] / d.nc[sites]) ** self.electrons * (
            p[sites] / d.nv[sites]
        ) ** self.holes
        weights = d.width[sites] * d.site_scale(trap, sites)
        if not np.any(weights):
            raise ValueError("Metastable profile must contain active sites")
        rate = (
            self.attempt_s
            * exp(-self.activation_eV / d.vt)
            * np.average(local, weights=weights)
        )
        if not isfinite(rate):
            raise ArithmeticError("Nonfinite transition rate")
        return rate


def condition(
    project, layer, donor, acceptor, forward, reverse, stages, initial_fraction=0.0
):
    """Return a frozen project at the input measurement T and a time series.

    The acceptor fraction is uniform within the selected layer. Forward is
    donor to acceptor. The two input levels describe *all* sites in each
    configuration. Their populations share the same density.
    """
    if type(layer) is not int or not 0 <= layer < len(project.layers):
        raise ValueError("Unknown layer")

    def as_type(x, cls):
        return x if isinstance(x, cls) else cls(**x)

    a, b = as_type(donor, Trap), as_type(acceptor, Trap)
    if (a.charge, b.charge) != ("donor", "acceptor") or a.density != b.density:
        raise ValueError("Use donor and acceptor levels at the same total density")
    if a.density_profile != b.density_profile:
        raise ValueError(
            "Metastable configurations must share the same density profile"
        )
    fwd, rev = ([as_type(x, Channel) for x in group] for group in (forward, reverse))
    if not (fwd or rev) or not stages or not 0 <= initial_fraction <= 1:
        raise ValueError("Specify kinetics, stages and an initial fraction in [0,1]")
    base = project.layers[layer]

    def freeze(f):
        levels = tuple(
            replace(t, density=t.density * w, tau_n=t.tau_n / w, tau_p=t.tau_p / w)
            for w, t in ((1.0 - f, a), (f, b))
            if w > 0.0
        )
        layers = list(project.layers)
        layers[layer] = replace(base, traps=base.traps + levels)
        return replace(project, layers=tuple(layers))

    rows = []
    fraction = float(initial_fraction)
    t = 0.0

    def segment(seconds, steps, bias_V, light, temperature_K=project.temperature):
        nonlocal t, fraction
        if not isfinite(seconds) or seconds <= 0 or type(steps) is not int or steps < 1:
            raise ValueError(
                "Supply positive duration and a positive integer step count"
            )
        dt = seconds / steps
        for j in range(steps + 1):
            d = Device(replace(freeze(fraction), temperature=temperature_K))
            state = d.solve(bias_V, light)
            n, p, *_ = d.fields(state.variables)
            sites = d.owner == layer
            k1, k2 = (
                sum(c.rate(d, sites, n, p, a) for c in group) for group in (fwd, rev)
            )
            v, current = d.terminal(state)
            rows.append(
                dict(
                    time_s=t,
                    acceptor_fraction=fraction,
                    donor_cm3=(1.0 - fraction) * a.density,
                    acceptor_cm3=fraction * b.density,
                    forward_per_s=k1,
                    reverse_per_s=k2,
                    temperature_K=temperature_K,
                    light=light,
                    internal_V=bias_V,
                    terminal_V=v,
                    J_A_cm2=current,
                )
            )
            if j < steps:
                k = k1 + k2
                if k:
                    weight = -expm1(-k * dt)
                    fraction = (1.0 - weight) * fraction + weight * (k1 / k)
                t += dt

    for stage in stages:
        segment(**stage)
    return freeze(fraction), {key: np.array([r[key] for r in rows]) for key in rows[0]}
