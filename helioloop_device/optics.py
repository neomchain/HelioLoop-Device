"""Spectral photon budgets on the electrical mesh. Bins are photons cm^-2 s^-1."""

from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files

import numpy as np
from scipy.constants import Boltzmann

from .engine import HC, Q


def _grid(wavelengths_nm):
    wl = np.asarray(wavelengths_nm, dtype=float)
    if (
        wl.ndim != 1
        or len(wl) < 2
        or not np.all(np.isfinite(wl))
        or np.any(np.diff(wl) <= 0)
        or wl[0] <= 0
    ):
        raise ValueError("Supply at least two increasing positive wavelengths in nm")
    return wl


def _pairs(x, y):
    return tuple(zip(x.tolist(), y.tolist()))


@lru_cache(maxsize=3)
def standard_spectrum(name="AM1.5G"):
    """ASTM G173-03 bins, 280–4000 nm. AM0 is the extraterrestrial column."""
    columns = {"AM0": 1, "AM1.5G": 2, "AM1.5D": 3}
    if name not in columns:
        raise ValueError("Choose AM0, AM1.5G or AM1.5D")
    data = files("helioloop_device").joinpath("data").joinpath("astmg173.csv")
    with data.open("rb") as f:
        table = np.loadtxt(f, delimiter=",", skiprows=2)
    wl = _grid(table[:, 0])
    weights = np.gradient(wl)
    weights[[0, -1]] *= 0.5
    return _pairs(wl, table[:, columns[name]] * weights * wl / (1e4 * HC))


def blackbody_spectrum(temperature_K, incident_W_cm2, wavelengths_nm):
    """Planck source normalized to the specified power over the sampled band."""
    if (
        not np.isfinite(temperature_K)
        or temperature_K <= 0
        or not np.isfinite(incident_W_cm2)
        or incident_W_cm2 < 0
    ):
        raise ValueError("Use a positive temperature and nonnegative in-band power")
    wl = _grid(wavelengths_nm)
    weights = np.gradient(wl)
    weights[[0, -1]] *= 0.5
    x = HC / (wl * Boltzmann * temperature_K)
    # Evaluate relative Planck radiance in log space, including the Wien tail.
    log_density = -x - np.log(-np.expm1(-x)) - 5 * np.log(wl)
    energy = weights * np.exp(log_density - np.max(log_density))
    return _pairs(wl, incident_W_cm2 * energy / energy.sum() * wl / HC)


def absorption_table(
    wavelengths_nm, gap_eV, coefficient_cm, exponent=0.5, *, urbach_eV=0.0
):
    """Power-law edge in cm^-1 with an optional tangent exponential tail."""
    if (
        not np.all(np.isfinite([gap_eV, coefficient_cm, exponent, urbach_eV]))
        or gap_eV <= 0
        or coefficient_cm < 0
        or exponent <= 0
        or urbach_eV < 0
    ):
        raise ValueError(
            "Use positive gap and exponent, nonnegative prefactor and tail energy"
        )
    wl = _grid(wavelengths_nm)
    alpha = coefficient_cm * np.maximum(HC / (Q * wl * gap_eV) - 1, 0) ** exponent
    if urbach_eV:
        # Match d ln(alpha)/dE = exponent/(E-Eg) = 1/Eu and alpha at the join.
        excess = HC / (Q * wl) - gap_eV
        join = exponent * urbach_eV
        below = excess < join
        at_join = coefficient_cm * (join / gap_eV) ** exponent
        alpha[below] = at_join * np.exp((excess[below] - join) / urbach_eV)
    if not np.isfinite(alpha).all():
        raise ArithmeticError("Nonfinite absorption coefficient")
    return _pairs(wl, alpha)


def transition_table(wavelengths_nm, transitions):
    """Sum independent absorption edges given as absorption_table keyword maps."""
    wl = _grid(wavelengths_nm)
    alpha = np.zeros_like(wl)
    terms = tuple(transitions)
    if not terms:
        raise ValueError("Supply at least one optical transition")
    for term in terms:
        alpha += np.asarray(absorption_table(wl, **term))[:, 1]
    if not np.isfinite(alpha).all():
        raise ArithmeticError("Nonfinite total absorption")
    return _pairs(wl, alpha)


def _bins(spectrum):
    bins = np.asarray(tuple(spectrum), dtype=float)
    if not len(bins):
        return np.empty(0), np.empty(0)
    if (
        bins.ndim != 2
        or bins.shape[1] != 2
        or not np.isfinite(bins).all()
        or np.any(bins[:, 0] <= 0)
        or np.any(bins[:, 1] < 0)
    ):
        raise ValueError(
            "Supply positive wavelengths and nonnegative integrated photon flux"
        )
    return bins.T


def filter_spectrum(spectrum, transmission=1.0, minimum_nm=0.0, maximum_nm=np.inf):
    """Return a new source. Tabulated filter transmission is zero outside its support."""
    wl, photons = _bins(spectrum)
    if not 0 <= minimum_nm <= maximum_nm:
        raise ValueError("Invalid spectral cutoffs")
    trans = np.asarray(transmission, dtype=float)
    if trans.ndim:
        if trans.ndim != 2 or trans.shape[1] != 2:
            raise ValueError(
                "Supply transmission or pairs of wavelength and transmission"
            )
        x, trans = trans.T
        x = _grid(x)
    if not np.isfinite(trans).all() or np.any((trans < 0) | (trans > 1)):
        raise ValueError("Transmission must lie in [0, 1]")
    if trans.ndim:
        trans = np.interp(wl, x, trans, left=0.0, right=0.0)
    return _pairs(wl, photons * trans * ((wl >= minimum_nm) & (wl <= maximum_nm)))


@dataclass(frozen=True)
class OpticalBudget:
    wavelength_nm: np.ndarray
    photon_flux: np.ndarray
    absorptance: np.ndarray  # layer × bin
    parasitic: np.ndarray  # subset of absorptance without photocarrier production
    transmittance: np.ndarray
    reflectance: np.ndarray
    filter_loss: np.ndarray
    generation: np.ndarray
    incident: float  # W/cm² before the injection filter

    @property
    def transmitted_spectrum(self):
        return _pairs(self.wavelength_nm, self.photon_flux * self.transmittance)

    @property
    def residual(self):
        return (
            1
            - self.absorptance.sum(axis=0)
            - self.transmittance
            - self.reflectance
            - self.filter_loss
        )


def _indices(layers, wl):
    indices = []
    for layer in layers:
        w, n, k = np.asarray(layer.refractive_index).T
        if len(w) > 1 and np.any((wl < w[0]) | (wl > w[-1])):
            raise ValueError(
                f"Extend the n,k table of {layer.name} to span the optical spectrum"
            )
        indices.append(np.interp(wl, w, n + 1j * k))
    return np.asarray(indices)


def _film_stack(layers, widths_nm, wl, angle_deg, polarization):
    """Scattering recursion for the coherent transfer matrix with air on both sides.

    Tangential electric fields are used for s and p. Every propagation factor
    decays away from its origin to avoid overflow in opaque films.
    """
    theta = np.deg2rad(angle_deg)
    n = _indices(layers, wl)
    q = np.sqrt(n**2 - np.sin(theta) ** 2)
    if np.any(q == 0):
        raise ValueError(
            "Exact critical incidence requires a limiting-angle calculation"
        )
    beta = 2j * np.pi * q / wl
    phase = np.exp(beta * np.array([w.sum() for w in widths_nm])[:, None])
    pols = ("s", "p") if polarization == "unpolarized" else (polarization,)
    absorption = np.zeros((sum(map(len, widths_nm)), len(wl)))
    reflection = np.zeros_like(wl)
    transmission = np.zeros_like(wl)
    for pol in pols:
        y0 = np.cos(theta) if pol == "s" else 1.0 / np.cos(theta)
        admittance = q if pol == "s" else n**2 / q
        y = [y0, *admittance, y0]
        # Effective reflection from the right edge of each film and amplitude
        # transmission across each interface including all internal reflections.
        right = [None] * len(layers)
        enter = [None] * len(layers)
        r = (y[-2] - y[-1]) / (y[-2] + y[-1])
        exit_t = 1.0 + r
        for i in reversed(range(len(layers))):
            right[i] = r
            delayed = r * phase[i] ** 2
            fresnel = (y[i] - y[i + 1]) / (y[i] + y[i + 1])
            den = 1 + fresnel * delayed
            enter[i] = (1 + fresnel) / den
            r = (fresnel + delayed) / den
        reflection += abs(r) ** 2
        forward = 1.0
        start = 0
        for i, widths in enumerate(widths_nm):
            left = forward * enter[i]
            forward = left * phase[i]
            back = forward * right[i]
            z = np.r_[0.0, np.cumsum(widths)][:, None]
            f = left * np.exp(beta[i] * z)
            b = back * np.exp(beta[i] * (z[-1] - z))
            # Integrate by differencing the exact Poynting flux at cell faces.
            flux = ((f + b) * np.conj(admittance[i] * (f - b))).real / y0
            loss = -np.diff(flux, axis=0)
            if np.any(loss < -1e-10):
                raise ArithmeticError("Negative absorption in a passive film")
            loss[:, n[i].imag == 0] = 0.0
            absorption[start : start + len(widths)] += np.maximum(loss, 0.0)
            start += len(widths)
        transmission += abs(forward * exit_t) ** 2
    return absorption / len(pols), reflection / len(pols), transmission / len(pols)


def _incoherent(depth, entry, near, far):
    cumulative = np.cumsum(depth, axis=0)
    tau = cumulative[-1]
    single = np.exp(-tau)
    # 1 - near*far*exp(-2*tau), avoiding cancellation for weak absorption.
    denominator = (1 - near * far) - near * far * np.expm1(-2 * tau)
    if np.any((denominator == 0) & (entry > 0)):
        raise ValueError("A perfectly reflecting, lossless cavity has no steady state")
    forward = np.divide(
        entry, denominator, out=np.zeros_like(tau), where=denominator > 0
    )
    back = forward * single * far
    transmission = forward * single * (1 - far)
    reflection = back * single * (1 - near)
    # Integrate photon loss over each control volume, without sampling its centre.
    left = np.empty_like(cumulative)
    left[0] = 0.0
    left[1:] = cumulative[:-1]
    incoming = np.exp(-left) * forward
    if far:
        incoming += np.exp(cumulative - tau) * back
    return -np.expm1(-depth) * incoming, reflection, transmission


def graded_alpha(grid, widths, wl):
    """Cell means of piecewise linear alpha(x, wavelength), in physical order."""
    edges = np.r_[0.0, np.cumsum(widths)]
    edges /= edges[-1]
    fractions = np.asarray([x for x, _ in grid])
    spectra = np.array(
        [np.interp(wl, *np.asarray(table).T, left=0.0, right=0.0) for _, table in grid]
    )
    knots = np.union1d(edges, fractions)
    ix = np.clip(np.searchsorted(fractions, knots) - 1, 0, len(grid) - 2)
    t = ((knots - fractions[ix]) / (fractions[ix + 1] - fractions[ix]))[:, None]
    alpha = spectra[ix] * (1 - t) + spectra[ix + 1] * t
    area = np.diff(knots)[:, None] * (alpha[:-1] + alpha[1:]) / 2
    return (
        np.add.reduceat(area, np.searchsorted(knots, edges[:-1]), axis=0)
        / np.diff(edges)[:, None]
    )


def trace(device, spectrum=None, *, opposite=False):
    """Coherent thin films or incoherent round trips in electrical layer order.

    Returns the optical source even if the DC solver uses a measured generation profile.
    Reflectance and transmittance refer to escape on the source and opposite sides.
    """
    project = device.project
    source = project.opposite_spectrum if opposite else project.spectrum
    wl, photons = _bins(source if spectrum is None else spectrum)
    width = device.width[1:-1]
    owner = device.owner[1:-1]
    direction = -1 if project.rear_illumination != opposite else 1
    near, far = (project.front_reflection, project.rear_reflection)[::direction]
    entry = project.front_transmission
    # Cells in traversal order. The reversed pass restores electrical order below.
    traversal = slice(None, None, direction)
    gap = device.eg[1:-1][traversal]
    base = device.alpha[1:-1][traversal]
    masks = [owner[traversal] == i for i in range(len(project.layers))]
    yields = np.asarray([layer.pair_yield for layer in project.layers])[
        owner[traversal]
    ]
    films = bool(project.layers[0].refractive_index)
    if films:
        widths_nm = [width[traversal][m] * 1e7 for m in masks[traversal]]
    tables = [
        (m, np.asarray(layer.absorption_table).T)
        for m, layer in zip(masks, project.layers)
        if layer.absorption_table
    ]
    budget = OpticalBudget(
        wl,
        photons,
        np.empty((len(project.layers), len(wl))),
        np.empty((len(project.layers), len(wl))),
        np.empty(len(wl)),
        np.empty(len(wl)),
        np.full(len(wl), 1.0 - entry),
        np.zeros(device.count),
        float(np.sum(HC * photons / wl)),
    )
    # Cap working memory even for a fine transport mesh or a long spectrum.
    block = max(1, 262144 // len(width))
    for start in range(0, len(wl), block):
        s = slice(start, start + block)
        above_gap = HC / (Q * wl[s]) >= gap[:, None]
        if films:
            absorbed, reflection, transmission = _film_stack(
                project.layers[traversal],
                widths_nm,
                wl[s],
                project.angle_deg,
                project.polarization,
            )
            absorbed *= entry
            budget.reflectance[s] = reflection * entry
            budget.transmittance[s] = transmission * entry
            pairs = absorbed * yields[:, None] * above_gap
        else:
            depth = np.where(above_gap, base[:, None], 0.0)
            for mask, (wavelengths, alpha) in tables:
                depth[mask] = np.interp(wl[s], wavelengths, alpha, left=0.0, right=0.0)
            for mask, layer in zip(masks, project.layers):
                if layer.absorption_grid:
                    local = width[traversal][mask][traversal]
                    depth[mask] = graded_alpha(layer.absorption_grid, local, wl[s])[
                        traversal
                    ]
            depth *= width[traversal, None]
            absorbed, budget.reflectance[s], budget.transmittance[s] = _incoherent(
                depth, entry, near, far
            )
            pairs = absorbed * yields[:, None]
        for i, mask in enumerate(masks):
            budget.absorptance[i, s] = absorbed[mask].sum(axis=0)
            budget.parasitic[i, s] = budget.absorptance[i, s] - pairs[mask].sum(axis=0)
        budget.generation[1:-1] += np.sum(pairs[traversal] * photons[s], axis=1) / width
    if not np.isfinite(budget.residual).all() or np.any(abs(budget.residual) > 1e-9):
        raise ArithmeticError("Optical photon balance failed")
    return budget
