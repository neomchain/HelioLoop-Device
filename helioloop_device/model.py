"""Versioned project model. Length cm internally, voltage V, energy eV, time s."""

import itertools
import json
import math
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path

from .tunneling import Barrier


def finite(value, name):
    if (
        isinstance(value, bool)
        or not isinstance(value, (float, int))
        or not math.isfinite(value)
    ):
        raise ValueError(f"{name} must be a finite number")


def _rows(data, size, name):
    if not isinstance(data, (tuple, list)) or len(data) == 1:
        raise ValueError(f"Supply at least two rows or an empty {name}")
    rows = []
    for row in data:
        if not isinstance(row, (tuple, list)) or len(row) != size:
            raise ValueError(f"Expected {size} columns in {name}")
        for x in row:
            finite(x, name)
        if rows and row[0] <= rows[-1][0]:
            raise ValueError(f"Coordinates in {name} must increase strictly")
        rows.append(tuple(row))
    return tuple(rows)


def _density_profile(data):
    rows = _rows(data, 2, "density_profile")
    if rows and (rows[0][0] != 0 or rows[-1][0] != 1 or min(y for _, y in rows) < 0):
        raise ValueError("Density scales must be nonnegative and span depths 0 to 1")
    return rows


def split_density_profile(rows):
    """Restrict a piecewise linear density scale to each half of its layer."""
    if not rows:
        return (), ()
    import numpy as np

    x, y = zip(*_density_profile(rows))
    mid = float(np.interp(0.5, x, y))
    left = tuple((2 * f, v) for f, v in rows if f < 0.5) + ((1.0, mid),)
    right = ((0.0, mid),) + tuple((2 * f - 1, v) for f, v in rows if f > 0.5)
    return left, right


_SUPPORT = {
    "single": (0, 0),
    "uniform": (-1, 1),
    "gaussian": (-4, 4),
    "exponential": (-6, 6),
    "tail": (-6, 0),
    "tail_up": (0, 6),
}


@dataclass(frozen=True)
class Trap:
    """SRH level or normalized independent-level ensemble. Energies from Ei, in eV."""

    tau_n: float = 1e-6
    tau_p: float = 1e-6
    offset_ev: float = 0.0
    density: float = 0.0
    charge: str = "neutral"
    distribution: str = "single"
    width_ev: float = 0.0
    bins: int = 9
    density_profile: tuple = ()
    capture_table: tuple = ()
    thermal_velocities: tuple = ()

    def __post_init__(self):
        for key in ("tau_n", "tau_p", "offset_ev", "density"):
            finite(getattr(self, key), key)
        if min(self.tau_n, self.tau_p) <= 0:
            raise ValueError("Capture lifetimes must be positive")
        if self.charge not in ("neutral", "donor", "acceptor") or self.density < 0:
            raise ValueError("Invalid SRH trap charge or density")
        if (self.charge == "neutral") != (self.density == 0):
            raise ValueError(
                "Give a positive density for a donor or acceptor level; neutral lifetimes are effective"
            )
        if self.distribution not in _SUPPORT:
            raise ValueError("Unsupported trap energy distribution")
        finite(self.width_ev, "width_ev")
        if self.width_ev < 0 or (self.distribution == "single") != (self.width_ev == 0):
            raise ValueError(
                "Distributed traps require positive width_ev, single levels require zero"
            )
        if type(self.bins) is not int or not 2 <= self.bins <= 128:
            raise ValueError("Supply 2 to 128 quadrature bins")
        object.__setattr__(
            self, "density_profile", _density_profile(self.density_profile)
        )
        rows = _rows(self.capture_table, 3, "capture_table")
        object.__setattr__(self, "capture_table", rows)
        v = self.thermal_velocities
        if not isinstance(v, (tuple, list)) or len(v) != (2 if rows else 0):
            raise ValueError(
                "Supply electron and hole thermal velocities only with a capture table"
            )
        object.__setattr__(self, "thermal_velocities", tuple(v))
        if rows:
            for value in v:
                finite(value, "thermal velocity")
            if self.density <= 0 or min(v) <= 0 or min(min(r[1:]) for r in rows) <= 0:
                raise ValueError(
                    "Tabulated capture needs positive density, velocities and cross sections"
                )
            low, high = self.energy_bounds
            eps = 8 * math.ulp(max(abs(low), abs(high), self.width_ev))
            if rows[0][0] > low + eps or rows[-1][0] < high - eps:
                raise ValueError(
                    "Capture table must cover the full energy distribution"
                )
            tn, tp = self._lifetimes(self.offset_ev)
            object.__setattr__(self, "tau_n", tn)
            object.__setattr__(self, "tau_p", tp)

    @property
    def energy_bounds(self):
        """Truncated integration interval in eV relative to the local intrinsic energy."""
        return tuple(
            self.offset_ev + z * self.width_ev for z in _SUPPORT[self.distribution]
        )

    def _lifetimes(self, energy):
        if not self.capture_table:
            return self.tau_n, self.tau_p
        import numpy as np

        energies, sn, sp = zip(*self.capture_table)
        out = []
        for v, sigma in zip(self.thermal_velocities, (sn, sp)):
            rate = self.density * v * float(np.interp(energy, energies, sigma))
            if not 0 < rate < math.inf or not math.isfinite(1 / rate):
                raise ValueError("Capture lifetime outside finite numerical range")
            out.append(1 / rate)
        return out

    def levels(self):
        """Return (weight, equivalent discrete trap) for each energy quadrature node."""
        if self.distribution == "single":
            level = (
                replace(self, capture_table=(), thermal_velocities=())
                if self.capture_table
                else self
            )
            return ((1.0, level),)
        import numpy as np

        z, weights = np.polynomial.legendre.leggauss(self.bins)
        if self.capture_table:
            lo, hi = _SUPPORT[self.distribution]
            # Kinks in sigma(E) and the exponential cusp need separate panels.
            edges = {lo, hi}
            if self.distribution == "exponential":
                edges.add(0)
            for energy, _, _ in self.capture_table:
                x = (energy - self.offset_ev) / self.width_ev
                if lo < x < hi and not any(
                    math.isclose(x, edge, rel_tol=2e-15) for edge in (lo, hi)
                ):
                    edges.add(x)
            a, b = np.array(list(itertools.pairwise(sorted(edges)))).T
            z = ((a + b)[:, None] / 2 + (b - a)[:, None] * z / 2).ravel()
            weights = ((b - a)[:, None] * weights / 2).ravel()
            if self.distribution == "gaussian":
                weights *= np.exp(-0.5 * z**2)
            elif self.distribution != "uniform":
                weights *= np.exp(-np.abs(z))
        elif self.distribution == "gaussian":
            z *= 4
            weights *= np.exp(-0.5 * z**2)
        elif self.distribution == "exponential":
            # Integrate each half separately to resolve the cusp at the mode.
            z = (z + 1) * 3
            weights *= np.exp(-z)
            z, weights = np.r_[-z, z], np.tile(weights, 2)
        elif self.distribution in ("tail", "tail_up"):
            z = (z + 1) * 3
            weights *= np.exp(-z)
            if self.distribution == "tail":
                z = -z
        levels = []
        for x, w in zip(z, weights / weights.sum()):
            w = float(w)
            energy = self.offset_ev + self.width_ev * float(x)
            tn, tp = self._lifetimes(energy)
            levels.append(
                (
                    w,
                    replace(
                        self,
                        offset_ev=energy,
                        density=self.density * w,
                        tau_n=tn / w,
                        tau_p=tp / w,
                        distribution="single",
                        width_ev=0.0,
                        capture_table=(),
                        thermal_velocities=(),
                    ),
                )
            )
        return tuple(levels)


@dataclass(frozen=True)
class Profile:
    """Spatial property over a layer's normalized depth, evaluated at mesh sites."""

    parameter: str
    points: tuple
    kind: str = "linear"
    center: float = 0.5
    sigma: float = 0.1
    composition: tuple = ()
    bowing: float = 0.0

    def __post_init__(self):
        positive = {"eg", "eps", "nc", "nv", "mu_n", "mu_p", "trap_scale"}
        if self.parameter not in positive | {
            "chi",
            "donors",
            "acceptors",
            "radiative",
            "auger_n",
            "auger_p",
            "alpha",
        }:
            raise ValueError(f"Unsupported profile {self.parameter}")
        if self.kind not in {
            "linear",
            "exponential",
            "gaussian",
            "erf",
            "erfc",
            "alloy",
        }:
            raise ValueError(f"Unsupported grading law {self.kind}")
        object.__setattr__(self, "points", tuple(map(tuple, self.points)))
        prev = -1
        for x, value in self.points:
            finite(x, "fraction")
            finite(value, self.parameter)
            if not prev < x <= 1:
                raise ValueError("Profile fractions must increase")
            if self.parameter != "chi" and value < 0:
                raise ValueError(f"Negative {self.parameter}")
            if (
                self.parameter in positive or self.kind == "exponential"
            ) and value <= 0:
                raise ValueError(f"{self.parameter} profile requires positive values")
            prev = x
        if len(self.points) < 2 or self.points[0][0] != 0 or prev != 1:
            raise ValueError("Profile must span depth fractions 0 to 1")
        finite(self.center, "center")
        finite(self.sigma, "sigma")
        if self.kind in {"gaussian", "erf", "erfc"} and (
            len(self.points) != 2 or self.sigma <= 0 or not 0 <= self.center <= 1
        ):
            raise ValueError("Supply two values, positive sigma and center in [0,1]")
        finite(self.bowing, "bowing")
        object.__setattr__(self, "composition", tuple(map(tuple, self.composition)))
        if self.kind != "alloy":
            if self.composition or self.bowing:
                raise ValueError("Composition and bowing require alloy grading")
            return
        if len(self.points) != 2:
            raise ValueError("Specify the two end-member properties of the alloy")
        if self.composition:
            prev = -1
            for x, y in self.composition:
                finite(x, "fraction")
                finite(y, "composition")
                if not prev < x <= 1 or not 0 <= y <= 1:
                    raise ValueError(
                        "Use increasing depths and mole fractions in [0,1]"
                    )
                prev = x
            if self.composition[0][0] != 0 or prev != 1:
                raise ValueError("Composition must span depth fractions 0 to 1")
        # Positive endpoints do not guarantee a positive bowed band gap.
        a, b = (point[1] for point in self.points)
        if self.bowing and abs(b - a) < abs(self.bowing):
            y = 0.5 * (1 - (b - a) / self.bowing)
            extreme = a * (1 - y) + b * y - self.bowing * y * (1 - y)
            finite(extreme, self.parameter)
            if (self.parameter != "chi" and extreme < 0) or (
                self.parameter in positive and extreme <= 0
            ):
                raise ValueError(f"Invalid interior {self.parameter} in alloy")

    def at(self, fraction):
        import numpy as np

        x, values = np.asarray(self.points, dtype=float).T
        if self.kind == "alloy":
            depth, mole = np.asarray(self.composition or ((0, 0), (1, 1))).T
            y = np.interp(fraction, depth, mole)
            return (1 - y) * values[0] + y * values[1] - self.bowing * y * (1 - y)
        if self.kind in {"erf", "erfc"}:
            from scipy.special import erfc

            z = (np.asarray(fraction) - self.center) / (math.sqrt(2) * self.sigma)
            if self.kind == "erfc":
                z = -z
            # Evaluate both tails directly for high dynamic range dopant profiles.
            return values[0] * (0.5 * erfc(z)) + values[1] * (0.5 * erfc(-z))
        if self.kind == "gaussian":
            z = (np.asarray(fraction) - self.center) / self.sigma
            return values[0] + (values[1] - values[0]) * np.exp(-0.5 * z**2)
        if self.kind == "exponential":
            return np.exp(np.interp(fraction, x, np.log(values)))
        return np.interp(fraction, x, values)


@dataclass(frozen=True)
class Transition:
    """Adding one electron. E relative to Ei, captures in cm³/s, g_next/g_prev."""

    offset_ev: float
    capture_n: float
    capture_p: float
    degeneracy: float = 1.0

    def __post_init__(self):
        for key, value in vars(self).items():
            finite(value, key)
        if min(self.capture_n, self.capture_p) < 0 or not (
            self.capture_n or self.capture_p
        ):
            raise ValueError(
                "A connected transition requires nonnegative captures and at least one carrier"
            )
        if self.degeneracy <= 0:
            raise ValueError("Transition degeneracy ratio must be positive")


@dataclass(frozen=True)
class MultiTrap:
    """Correlated defect, concentration cm⁻³ and charge of the empty center."""

    density: float
    initial_charge: int
    transitions: tuple[Transition, ...]
    density_profile: tuple = ()

    def __post_init__(self):
        object.__setattr__(
            self, "density_profile", _density_profile(self.density_profile)
        )
        finite(self.density, "density")
        if self.density <= 0 or type(self.initial_charge) is not int:
            raise ValueError("Use positive center density and integer initial_charge")
        if not self.transitions:
            raise ValueError("Supply at least one transition")
        object.__setattr__(
            self,
            "transitions",
            tuple(
                Transition(**t) if isinstance(t, dict) else t for t in self.transitions
            ),
        )
        if any(not isinstance(t, Transition) for t in self.transitions):
            raise ValueError("Invalid charge-state transition")


@dataclass(frozen=True)
class InterfaceTrap:
    """Shared SRH sheet. Speeds in cm/s, level above the higher valence edge."""

    sn_left: float
    sn_right: float
    sp_left: float
    sp_right: float
    above_ev: float
    density: float = 0.0  # charged sites per cm²
    charge: str = "neutral"

    def __post_init__(self):
        for name, value in vars(self).items():
            if name == "charge":
                continue
            finite(value, name)
            if value < 0:
                raise ValueError("Negative interface trap parameter")
        if not (self.sn_left + self.sn_right and self.sp_left + self.sp_right):
            raise ValueError("Interface trap requires both carrier species")
        if self.charge not in ("neutral", "donor", "acceptor") or (
            (self.charge == "neutral") != (self.density == 0)
        ):
            raise ValueError(
                "A charged sheet needs positive density, a neutral sheet uses only effective speeds"
            )


@dataclass(frozen=True)
class Layer:
    name: str
    width_um: float
    doping: float
    eg: float = 1.12
    chi: float = 4.05
    eps: float = 11.7
    nc: float = 2.8e19
    nv: float = 1.04e19
    mu_n: float = 1350.0
    mu_p: float = 480.0
    doping_end: float | None = None
    radiative: float = 0.0
    auger_n: float = 0.0
    auger_p: float = 0.0
    alpha: float = 1e4
    absorption_table: tuple = ()
    traps: tuple = field(default_factory=lambda: (Trap(),))
    profiles: tuple[Profile, ...] = ()
    vsat_n: float = 0.0  # cm/s, zero disables velocity saturation
    vsat_p: float = 0.0
    refractive_index: tuple = ()  # wavelength nm, n, k
    pair_yield: float = 1.0
    absorption_grid: tuple = ()  # (fractional depth, ((nm, cm^-1), ...))
    multivalent: tuple[MultiTrap, ...] = ()

    def __post_init__(self):
        if not self.name.strip():
            raise ValueError("Give the layer a name")
        object.__setattr__(self, "absorption_grid", tuple(self.absorption_grid))
        if self.absorption_grid:
            if (
                self.refractive_index
                or self.absorption_table
                or any(p.parameter == "alpha" for p in self.profiles)
            ):
                raise ValueError("Use one absorption law per layer")
            grid = tuple(
                (x, tuple(map(tuple, table))) for x, table in self.absorption_grid
            )
            if grid[0][0] != 0 or grid[-1][0] != 1:
                raise ValueError("Span normalized depths 0 through 1")
            last = -1
            for x, table in grid:
                finite(x, "depth")
                if x <= last or len(table) < 2:
                    raise ValueError(
                        "Use increasing depths with at least two wavelengths each"
                    )
                check_pairs(table, "absorption grid", increasing=True)
                last = x
            object.__setattr__(self, "absorption_grid", grid)
        for key in (
            "width_um",
            "eg",
            "eps",
            "nc",
            "nv",
            "mu_n",
            "mu_p",
            "vsat_n",
            "vsat_p",
            "alpha",
            "radiative",
            "auger_n",
            "auger_p",
            "doping",
            "chi",
        ):
            val = getattr(self, key)
            finite(val, key)
            if key not in ("doping", "chi") and (
                val < 0
                or (
                    val == 0
                    and key in ("width_um", "eg", "eps", "nc", "nv", "mu_n", "mu_p")
                )
            ):
                raise ValueError(f"Invalid {key} for {self.name}")
        if self.doping_end is not None:
            finite(self.doping_end, "doping_end")
        check_pairs(self.absorption_table, "absorption table", increasing=True)
        if any(not isinstance(t, Trap) for t in self.traps):
            raise ValueError("Invalid trap")
        if any(not isinstance(t, MultiTrap) for t in self.multivalent):
            raise ValueError("Invalid multivalent center")
        if any(not isinstance(p, Profile) for p in self.profiles):
            raise ValueError("Invalid spatial profile")
        keys = {p.parameter for p in self.profiles}
        if len(keys) != len(self.profiles):
            raise ValueError("Duplicate spatial profile")
        if keys & {"donors", "acceptors"} and (
            self.doping or self.doping_end is not None
        ):
            raise ValueError(
                "Set doping to 0 and omit doping_end when defining dopant profiles"
            )
        if self.absorption_table and "alpha" in keys:
            raise ValueError("Choose an absorption table or a graded alpha")
        if self.refractive_index and (self.absorption_table or "alpha" in keys):
            raise ValueError("Use n,k or absorption profiles separately")
        previous = 0
        for wavelength, n, k in self.refractive_index:
            finite(wavelength, "wavelength")
            finite(n, "refractive index n")
            finite(k, "extinction coefficient k")
            if wavelength <= previous or n <= 0 or k < 0:
                raise ValueError(
                    "Use increasing positive wavelengths, n > 0 and k >= 0"
                )
            previous = wavelength
        finite(self.pair_yield, "pair_yield")
        if not 0 <= self.pair_yield <= 1:
            raise ValueError("pair_yield must be in [0,1]")


def check_pairs(pairs, label, increasing=False):
    prev = 0.0
    for x, y in pairs:
        finite(x, label)
        finite(y, label)
        if x <= 0 or y < 0 or (increasing and x <= prev):
            raise ValueError(f"Invalid {label}")
        prev = x


@dataclass(frozen=True)
class Project:
    name: str
    layers: tuple[Layer, ...]
    temperature: float = 300.0
    # Each bin contains integrated incident photons cm^-2 s^-1 at wavelength nm.
    spectrum: tuple = ((650.0, 3.2e17),)
    cells_per_layer: int = 40
    series: float = 0.0
    shunt_conductance: float = 0.0
    # Neutral midgap sheet SRH, symmetric capture speed cm/s, first cell to right.
    interface_s: tuple = ()
    mesh_grading: float = 0.0
    left_contact: tuple = (None, None)
    right_contact: tuple = (None, None)
    left_work_function: float | None = None
    right_work_function: float | None = None
    generation_profile: tuple = ()  # depth in um, volumetric pairs per cm³ per s
    profile_incident_power: float | None = None  # W/cm² when an external G(x) is used
    mesh_fractions: tuple = ()  # optional faces within each layer, from zero to one
    method: str = "newton"
    max_iterations: int = 100
    tolerance: float = 1e-9
    # When present, these replace the one-sided interface_s approximation.
    interface_traps: tuple[InterfaceTrap, ...] = ()
    front_transmission: float = 1.0
    front_reflection: float = 0.0
    rear_reflection: float = 0.0
    rear_illumination: bool = False
    thermionic: tuple = ()  # directional electron and hole speeds, cm/s
    sheet_charge: tuple = ()  # fixed signed charges per cm²
    reference_temperature: float | None = None
    angle_deg: float = 0.0
    polarization: str = "unpolarized"
    statistics_convention: str = "si"
    opposite_spectrum: tuple = ()
    barriers: tuple[Barrier, ...] = ()
    richardson_masses: tuple = ()  # effective electron and hole masses, units of m₀

    def __post_init__(self):
        if self.statistics_convention not in ("si", "legacy-25.9mV"):
            raise ValueError("Choose SI or legacy-25.9mV carrier statistics")
        if not all(isinstance(b, Barrier) for b in self.barriers):
            raise ValueError("Invalid tunneling barriers")
        if not self.layers or not all(isinstance(l, Layer) for l in self.layers):
            raise ValueError("At least one material layer is required")
        if (
            isinstance(self.cells_per_layer, bool)
            or not isinstance(self.cells_per_layer, int)
            or self.cells_per_layer < 2
        ):
            raise ValueError("At least two cells per layer are required")
        for key in ("temperature", "series", "shunt_conductance", "mesh_grading"):
            finite(getattr(self, key), key)
        if (
            self.temperature <= 0
            or min(self.series, self.shunt_conductance, self.mesh_grading) < 0
            or self.mesh_grading > 5
        ):
            raise ValueError("Invalid project parameters")
        if self.interface_s and len(self.interface_s) != len(self.layers) - 1:
            raise ValueError("Supply one interface speed per internal boundary")
        for key in ("front_transmission", "front_reflection", "rear_reflection"):
            finite(getattr(self, key), key)
            if not 0 <= getattr(self, key) <= 1:
                raise ValueError(f"{key} must be in [0,1]")
        if type(self.rear_illumination) is not bool:
            raise ValueError("rear_illumination must be a boolean")
        finite(self.angle_deg, "angle_deg")
        if not 0 <= self.angle_deg < 90 or self.polarization not in (
            "s",
            "p",
            "unpolarized",
        ):
            raise ValueError(
                "Use incidence in [0,90) degrees and s, p or unpolarized light"
            )
        if any(layer.refractive_index for layer in self.layers):
            if not all(layer.refractive_index for layer in self.layers):
                raise ValueError(
                    "Supply refractive_index for every layer in a coherent stack"
                )
            if self.front_reflection or self.rear_reflection:
                raise ValueError(
                    "Coherent optics determines Fresnel reflections automatically"
                )
        elif self.angle_deg or self.polarization != "unpolarized":
            raise ValueError(
                "Angle and polarization require tabulated refractive indices"
            )
        if self.reference_temperature is not None:
            finite(self.reference_temperature, "reference_temperature")
            if self.reference_temperature <= 0:
                raise ValueError("Reference temperature must be positive")
        for key in ("sheet_charge", "thermionic", "richardson_masses"):
            values = getattr(self, key)
            if values and len(values) != len(self.layers) - 1:
                raise ValueError(f"Supply one {key} entry per internal boundary")
        for value in self.sheet_charge:
            finite(value, "sheet_charge")
        if self.thermionic and self.richardson_masses:
            raise ValueError("Select either transfer speeds or Richardson masses")
        for mn, mp in self.richardson_masses:
            finite(mn, "electron mass")
            finite(mp, "hole mass")
            if min(mn, mp) <= 0:
                raise ValueError("Positive Richardson masses required")
        for sn, sp in self.thermionic:
            finite(sn, "thermionic electron speed")
            finite(sp, "thermionic hole speed")
            if min(sn, sp) <= 0:
                raise ValueError("Positive thermionic speeds required")
        if self.interface_traps and (
            len(self.interface_traps) != len(self.layers) - 1
            or not all(isinstance(t, InterfaceTrap) for t in self.interface_traps)
        ):
            raise ValueError("Supply one interface trap per internal boundary")
        if (self.thermionic or self.richardson_masses) and any(
            t.density <= 0 for t in self.interface_traps
        ):
            raise ValueError(
                "Joint transfer and capture require a charged sheet at each boundary"
            )
        for s in self.interface_s:
            finite(s, "interface_s")
            if s < 0:
                raise ValueError("Interface speed must be nonnegative")
        check_pairs(self.spectrum, "spectrum")
        check_pairs(self.opposite_spectrum, "opposite spectrum")
        if self.opposite_spectrum and (self.generation_profile or not self.spectrum):
            raise ValueError("Supply both incident beams without external generation")
        if (
            self.method not in ("newton", "gummel")
            or type(self.max_iterations) is not int
            or self.max_iterations < 1
        ):
            raise ValueError("Select newton or gummel and a positive iteration limit")
        finite(self.tolerance, "tolerance")
        if not 0 < self.tolerance <= 1e-3:
            raise ValueError("Tolerance must be positive and at most 1e-3")
        if self.mesh_fractions:
            if len(self.mesh_fractions) != len(self.layers):
                raise ValueError("Supply separate mesh faces for each layer")
            for faces in self.mesh_fractions:
                if len(faces) < 3 or faces[0] != 0 or faces[-1] != 1:
                    raise ValueError(
                        "Mesh fractions must span 0 through 1 with at least two cells"
                    )
                for a, b in itertools.pairwise(faces):
                    finite(b, "mesh fraction")
                    if b <= a:
                        raise ValueError("Mesh fractions must increase")
        for value in (
            self.left_work_function,
            self.right_work_function,
            self.profile_incident_power,
        ):
            if value is not None:
                finite(value, "work function or incident power")
                if value <= 0:
                    raise ValueError(
                        "Work functions and declared incident power must be positive"
                    )
        if self.generation_profile:
            end = sum(l.width_um for l in self.layers)
            previous = -1.0
            for x, g in self.generation_profile:
                finite(x, "depth")
                finite(g, "generation")
                if x <= previous or g < 0:
                    raise ValueError(
                        "Supply increasing depths and nonnegative generation"
                    )
                previous = x
            if self.generation_profile[0][0] != 0 or not math.isclose(
                previous, end, rel_tol=1e-10
            ):
                raise ValueError(
                    "Generation profile must span both contacts in micrometres"
                )
        for contact in (self.left_contact, self.right_contact):
            if len(contact) != 2:
                raise ValueError("Contacts require electron and hole surface speeds")
            for speed in contact:
                if speed is not None:
                    finite(speed, "contact speed")
                    if speed < 0:
                        raise ValueError("Contact speeds must be nonnegative")

    def to_dict(self):
        return {"schema": 1, **asdict(self)}

    def save(self, path):
        Path(path).write_text(
            json.dumps(self.to_dict(), indent=2, allow_nan=False) + "\n",
            encoding="utf-8",
        )

    @classmethod
    def from_dict(cls, data):
        raw = dict(data)
        if raw.pop("schema", None) != 1:
            raise ValueError("Unsupported device project schema")
        layers = []
        for item in raw.pop("layers"):
            layer = dict(item)
            if "traps" in layer:
                layer["traps"] = tuple(Trap(**t) for t in layer["traps"])
            if "multivalent" in layer:
                layer["multivalent"] = tuple(
                    MultiTrap(**t) for t in layer["multivalent"]
                )
            if "profiles" in layer:
                layer["profiles"] = tuple(Profile(**p) for p in layer["profiles"])
            if "absorption_table" in layer:
                layer["absorption_table"] = tuple(map(tuple, layer["absorption_table"]))
            if "refractive_index" in layer:
                layer["refractive_index"] = tuple(map(tuple, layer["refractive_index"]))
            layers.append(Layer(**layer))
        if "spectrum" in raw:
            raw["spectrum"] = tuple(map(tuple, raw["spectrum"]))
        if "opposite_spectrum" in raw:
            raw["opposite_spectrum"] = tuple(map(tuple, raw["opposite_spectrum"]))
        if "barriers" in raw:
            raw["barriers"] = tuple(Barrier(**b) for b in raw["barriers"])
        if "interface_traps" in raw:
            raw["interface_traps"] = tuple(
                InterfaceTrap(**t) for t in raw["interface_traps"]
            )
        if "generation_profile" in raw:
            raw["generation_profile"] = tuple(map(tuple, raw["generation_profile"]))
        if "mesh_fractions" in raw:
            raw["mesh_fractions"] = tuple(map(tuple, raw["mesh_fractions"]))
        if "thermionic" in raw:
            raw["thermionic"] = tuple(map(tuple, raw["thermionic"]))
        if "richardson_masses" in raw:
            raw["richardson_masses"] = tuple(map(tuple, raw["richardson_masses"]))
        for key in ("interface_s", "left_contact", "right_contact", "sheet_charge"):
            if key in raw:
                raw[key] = tuple(raw[key])
        return cls(layers=tuple(layers), **raw)

    @classmethod
    def load(cls, path):
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8-sig")))


def silicon():
    return Project(
        "Silicon n–p junction",
        (Layer("n emitter", 0.4, 1e17), Layer("p base", 4.0, -1e16)),
        mesh_grading=1.6,
    )


# Editable illustrative input values; no fitted outputs or device certifications.
MATERIALS = {
    "Silicon": Layer("Silicon", 1.0, 0.0),
    # Extracted from the independently checked Sesame tutorial stack.
    "CdS · Sesame": Layer(
        "CdS",
        0.025,
        1e17,
        eg=2.4,
        chi=4.0,
        eps=10.0,
        nc=2.2e18,
        nv=1.8e19,
        mu_n=100.0,
        mu_p=25.0,
        alpha=2.3e4,
        traps=(Trap(1e-8, 1e-13),),
    ),
    "CdTe · Sesame": Layer(
        "CdTe",
        4.0,
        -1e15,
        eg=1.5,
        chi=3.9,
        eps=9.4,
        nc=8e17,
        nv=1.8e19,
        mu_n=320.0,
        mu_p=40.0,
        alpha=2.3e4,
        traps=(Trap(5e-9, 5e-9),),
    ),
    "CdTe": Layer(
        "CdTe",
        2.0,
        -1e15,
        eg=1.45,
        chi=4.3,
        eps=10.2,
        nc=8e17,
        nv=1.8e19,
        mu_n=320.0,
        mu_p=40.0,
        alpha=5e4,
    ),
    "CIGS": Layer(
        "CIGS",
        2.0,
        -1e16,
        eg=1.18,
        chi=4.5,
        eps=13.6,
        nc=2.2e18,
        nv=1.8e19,
        mu_n=100.0,
        mu_p=25.0,
        alpha=5e4,
    ),
    "Perovskite": Layer(
        "Perovskite",
        0.6,
        0.0,
        eg=1.55,
        chi=3.9,
        eps=25.0,
        nc=1e18,
        nv=1e18,
        mu_n=10.0,
        mu_p=10.0,
        alpha=8e4,
    ),
}
