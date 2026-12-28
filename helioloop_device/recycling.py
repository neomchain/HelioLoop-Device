"""Photon recycling in one absorber layer of a planar stack (ray optics).

Radiative recombination emits photons. Some of them are absorbed again inside the
absorber and make new electron-hole pairs somewhere else. This module computes where
(a reabsorption matrix) and solves it self-consistently with drift-diffusion.

Model and limits
----------------
* Emission spectrum from the layer's own absorption (van Roosbroeck-Shockley).
* Isotropic emission, incoherent rays, multiple reflections between both faces.
* Front face: total internal reflection outside the escape cone, ``front_reflectance``
  inside it. Back face: ``back_reflectance`` for all angles; the rest is lost.
* Other layers are treated as transparent to the emitted light (optimistic).
* ``radiative`` of the layer must be the INTERNAL coefficient. A coefficient fitted
  to external optical decay may already contain recycling; using it here would count
  recycling twice.
"""

from dataclasses import dataclass, replace

import numpy as np

from .analysis import metrics

HC_EV_NM = 1239.84198


@dataclass(frozen=True)
class Optics:
    n_absorber: float = 2.5
    n_outside: float = 1.0
    front_reflectance: float = 0.0
    back_reflectance: float = 0.9

    def __post_init__(self):
        if not self.n_absorber > self.n_outside > 0:
            raise ValueError("Need n_absorber > n_outside > 0")
        for value in (self.front_reflectance, self.back_reflectance):
            if not 0 <= value <= 1:
                raise ValueError("Reflectances must lie between 0 and 1")


def emission_spectrum(layer, temperature, points=60):
    """Photon energies (eV), absorption (1/cm) and normalised emission weights."""
    kt = 8.617333262e-5 * temperature
    energy = np.linspace(max(layer.eg - 0.15, 0.1), layer.eg + 0.40, points)
    if layer.absorption_table:
        wavelength, alpha = np.asarray(layer.absorption_table, float).T
        absorption = np.interp(HC_EV_NM / energy, wavelength, alpha, left=0.0, right=0.0)
    else:
        absorption = np.where(energy >= layer.eg, float(layer.alpha), 0.0)
    weight = absorption * energy**2 * np.exp(-(energy - layer.eg) / kt)
    keep = (absorption > 1.0) & (weight > 0)
    if not keep.any():
        raise ValueError("The layer has no absorption near its band gap")
    return energy[keep], absorption[keep], weight[keep] / weight[keep].sum()


def internal_radiative_coefficient(layer, temperature, n_absorber=2.5, points=400):
    """Internal B (cm^3/s) from the layer's absorption (van Roosbroeck-Shockley).

    B = 8 pi n^2 / (h^3 c^2) * integral of alpha E^2 exp(-E/kT) dE / ni^2.
    Compare it with the ``radiative`` value of your material before using either.
    """
    kt = 8.617333262e-5 * temperature
    h_ev, c_cm = 4.135667696e-15, 2.99792458e10
    energy, absorption, _ = emission_spectrum(layer, temperature, points)
    ni2 = layer.nc * layer.nv * np.exp(-layer.eg / kt)
    flux = 8 * np.pi * n_absorber**2 / (h_ev**3 * c_cm**2)
    values = absorption * energy**2 * np.exp(-energy / kt)
    integral = np.sum((values[1:] + values[:-1]) * np.diff(energy)) / 2
    return float(flux * integral / ni2)


def _angles(optics, inner=32, outer=16):
    """Direction cosines and weights on (0, 1), split at the escape cone."""
    critical = np.sqrt(1 - (optics.n_outside / optics.n_absorber) ** 2)
    mu, weight = [], []
    for low, high, count in ((0.0, critical, inner), (critical, 1.0, outer)):
        x, w = np.polynomial.legendre.leggauss(count)
        mu.append(low + (high - low) * (x + 1) / 2)
        weight.append((high - low) * w / 2)
    mu, weight = np.concatenate(mu), np.concatenate(weight)
    front = np.where(mu < critical, 1.0, optics.front_reflectance)
    return mu, weight, front


def reabsorption(widths, alpha, spectrum_weight, optics):
    """Where emitted photons end up, for absorber cells of the given widths (cm).

    Returns ``(P, front, back)``. ``P[i, j]`` is the fraction of photons emitted
    uniformly in cell ``j`` that is absorbed in cell ``i``; ``front[j]`` and
    ``back[j]`` are the fractions that leave through each face. For every ``j``
    ``P[:, j].sum() + front[j] + back[j] == 1``.
    """
    w = np.asarray(widths, float)
    edges = np.r_[0.0, np.cumsum(w)]
    d = edges[-1]
    size = len(w)
    mu, mu_weight, front_r = _angles(optics)
    back_r = optics.back_reflectance
    total = np.zeros((size, size))
    out_front, out_back = np.zeros(size), np.zeros(size)
    low, high = edges[:-1], edges[1:]
    lower = np.tri(size, k=-1, dtype=bool)  # i > j
    for a, sw in zip(alpha, spectrum_weight):
        for m, mw, rf in zip(mu, mu_weight, front_r):
            k = a / m
            span = -np.expm1(-k * w)  # 1 - exp(-k w)
            near_front = np.exp(-k * low) * span / k  # integral of exp(-k x)
            near_back = np.exp(-k * (d - high)) * span / k  # of exp(-k (d - x))
            round_trip = np.exp(-2 * k * d)
            # exp(-k |x - x'|), integrated over both cells
            gap = np.maximum(low[:, None] - high[None, :], 0)
            direct = np.exp(-k * gap) * np.outer(span, span) / k**2
            direct = np.where(lower, direct, direct.T)
            np.fill_diagonal(direct, 2 * (w / k - span / k**2))
            # exp(-k (2d - |x - x'|)), integrated over both cells
            far = np.where(lower, np.exp(-k * d) * np.outer(near_back, near_front), 0)
            far = far + far.T
            same = 2 * (
                np.exp(-k * (2 * d - w)) / k**2
                - round_trip / k**2
                - w * round_trip / k
            )
            np.fill_diagonal(far, same)
            denominator = 1 - rf * back_r * round_trip
            images = (
                direct
                + rf * np.outer(near_front, near_front)
                + back_r * np.outer(near_back, near_back)
                + rf * back_r * far
            )
            share = sw * mw
            total += share * (a / (2 * m)) * images / denominator / w[None, :]
            to_front = (near_front + back_r * np.exp(-k * d) * near_back) / denominator
            to_back = (near_back + rf * np.exp(-k * d) * near_front) / denominator
            out_front += share * 0.5 * (1 - rf) * to_front / w
            out_back += share * 0.5 * (1 - back_r) * to_back / w
    return total, out_front, out_back


class RecyclingDevice:
    """A :class:`Device` with photon recycling in one absorber layer."""

    def __init__(self, device, layer, optics=Optics(), tolerance=1e-5, iterations=40):
        self.device = device
        self.tolerance = tolerance
        self.iterations = iterations
        self.cells = np.flatnonzero((device.owner == layer) & (device.width > 0))
        energy_data = emission_spectrum(
            device.project.layers[layer], device.project.temperature
        )
        self.widths = device.width[self.cells]
        # "front" is the face the sunlight enters; kernel cells are ordered from it.
        order = slice(None, None, -1) if device.project.rear_illumination else slice(None)
        matrix, front, back = reabsorption(
            self.widths[order], energy_data[1], energy_data[2], optics
        )
        self.matrix = matrix[order][:, order]
        self.front, self.back = front[order], back[order]
        self.fraction = self.matrix.sum(axis=0)  # reabsorbed share per emitting cell
        self._generation = device.generation.copy()
        self._radiative = device.radiative.copy()
        self._reduced = self._radiative.copy()
        self._reduced[self.cells] *= 1 - self.fraction
        self._correction = np.zeros_like(self._generation)

    @property
    def mean_fraction(self):
        return float(np.average(self.fraction, weights=self.widths))

    def solve(self, voltage, light=1.0, previous=None):
        """Return ``(state, [external voltage, current])`` with recycling."""
        if light <= 0:
            raise ValueError("Photon recycling needs a positive light level")
        device, cells = self.device, self.cells
        state, correction = previous, self._correction.copy()
        scale = max(float(np.max(np.abs(self._generation))) * light, 1.0)
        try:
            device.radiative = self._reduced
            for _ in range(self.iterations):
                device.generation = self._generation + correction / light
                state = device.solve(voltage, light, state)
                nodes, _faces = device.profile(state)
                reduced = np.where(self._reduced[cells] > 0, self._reduced[cells], 1)
                emitted = (
                    self._radiative[cells]
                    * nodes["radiative_cm3_s"][cells]
                    / reduced
                )
                new = np.zeros_like(correction)
                new[cells] = (
                    self.matrix @ (emitted * self.widths) / self.widths
                    - self.fraction * emitted
                )
                change = float(np.max(np.abs(new - correction)))
                if change <= self.tolerance * scale:
                    break
                correction = new
            else:
                raise RuntimeError("Photon recycling iteration did not converge")
            self._correction = correction
            return state, device.terminal(state)
        finally:
            device.generation = self._generation
            device.radiative = self._radiative

    def jv(self, voltages, light=1.0):
        """J-V metrics. Starts with the project's method, then tries Newton."""
        device = self.device
        start = device.project
        newton = replace(start, method="newton", max_iterations=80)
        state, points = None, []
        self._correction[:] = 0
        try:
            for index, voltage in enumerate(voltages):
                try:
                    device.project = start if index == 0 else newton
                    try:
                        state, point = self.solve(float(voltage), light, state)
                    except Exception:
                        device.project = start
                        state, point = self.solve(float(voltage), light, state)
                except Exception:
                    # A stall right at open circuit: extend the last two points.
                    if len(points) < 2 or -points[-1][1] > 0.4 * -points[0][1]:
                        raise
                    (v1, j1), (v2, j2) = points[-2], points[-1]
                    points.append([v2 - j2 * (v2 - v1) / (j2 - j1) + 1e-6, 1e-9])
                    break
                points.append(point)
                if index and point[1] >= 0:
                    break
        finally:
            device.project = start
        return metrics(np.array(points), device.incident)
