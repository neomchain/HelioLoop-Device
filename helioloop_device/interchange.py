"""Conservative readers for two-column SCAPS optical and grading tables."""

import re
from pathlib import Path

import numpy as np

from .engine import HC
from .model import Profile

# Input in SI except for eV, dimensionless values, wavelengths (nm) and depths (µm).
_SCALE = {
    "donors": 1e-6,
    "acceptors": 1e-6,
    "nc": 1e-6,
    "nv": 1e-6,
    "eg": 1.0,
    "chi": 1.0,
    "eps": 1.0,
    "trap_scale": 1.0,
    "mu_n": 1e4,
    "mu_p": 1e4,
    "alpha": 1e-2,
    "radiative": 1e6,
    "auger_n": 1e12,
    "auger_p": 1e12,
}


def _table(path):
    """Skip an initial textual header and reject ambiguous or damaged rows."""
    raw = Path(path).read_bytes()
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = raw.decode("latin1")
    header, rows = [], []
    for line_no, line in enumerate(text.rstrip("\x1a\r\n ").splitlines(), 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith((">", "/", "#")):
            if not rows:
                header.append(line.lstrip(">/# ").lower())
            continue
        values = line.split()
        try:
            x, y = map(float, values)
        except ValueError as exc:
            if rows or re.match(r"^[+\-]?(?:[.\d]|inf\b|nan\b)", line, re.I):
                raise ValueError(f"Expected two columns at line {line_no}") from exc
            header.append(line.lower())
            continue
        if not np.isfinite([x, y]).all() or (rows and x <= rows[-1][0]):
            raise ValueError(
                f"Expected finite values and increasing coordinates at line {line_no}"
            )
        rows.append((x, y))
    if not rows:
        raise ValueError("No two-column data")
    return "\n".join(header), *np.asarray(rows).T


def read_spe(path):
    """Import nm and integrated W/m² per bin as incident photon bins."""
    header, wave, power = _table(path)
    if np.any(wave <= 0) or np.any(power < 0):
        raise ValueError("Require positive wavelength and nonnegative power")
    # Some integrated spectra mention padding in W/m²/nm in prose. Check the
    # actual column label instead of rejecting the metadata of those files.
    if re.search(r"/\s*nm\b|nm\^?-1\b", header.split("\n")[-1]):
        raise ValueError(
            "Use read_irradiance for spectral density, or supply W/m² per bin"
        )
    return tuple(zip(wave.tolist(), (power * wave / (1e4 * HC)).tolist()))


def read_abs(path):
    """Import wavelength in nm and absorption coefficient in m⁻¹."""
    header, wave, alpha = _table(path)
    if len(wave) < 2 or np.any(wave <= 0) or np.any(alpha < 0):
        raise ValueError(
            "Supply at least two positive wavelengths with nonnegative absorption"
        )
    if re.search(r"1\s*/\s*cm|cm\s*\^?\s*-\s*1", header.split("\n")[-1]):
        raise ValueError("Expected SCAPS absorption in m^-1")
    return tuple(zip(wave.tolist(), (alpha / 100.0).tolist()))


def _keyword(header, keyword):
    tokens = set(re.findall(rf"^(?:{keyword})\s*:\s*(\S+)", header, re.M))
    if len(tokens) > 1:
        raise ValueError(f"Conflicting {keyword} declarations")
    return next(iter(tokens), None)


def _grading(path):
    header, x, values = _table(path)
    if len(x) < 2 or _keyword(header, "range") == "shared":
        raise ValueError("Supply a grading table for one layer with two or more points")
    kind = _keyword(header, "interpolation") or "linear"
    if kind not in ("linear", "logarithmic", "log"):
        raise ValueError("Unsupported interpolation law")
    if kind != "linear" and np.any(values <= 0):
        raise ValueError("Logarithmic grading requires positive ordinates")
    return header, x, values, kind != "linear"


def _depth(header, x, width_um, position):
    declared = _keyword(header, "position|thickness")
    if position and declared and position != declared:
        raise ValueError("Position argument conflicts with file header")
    mode = position or declared or "absolute"
    if mode not in ("absolute", "relative"):
        raise ValueError("Choose absolute or relative position")
    if re.match(r"^y\s*\(composition\)", header.split("\n")[-1]):
        raise ValueError(
            "Supply composition=path for a property defined versus composition"
        )
    depth = x / width_um if mode == "absolute" else x
    if depth[0] > 0 or depth[-1] < 1:
        raise ValueError("Grading must cover the layer without extrapolation")
    return depth


def read_grd(path, parameter, width_um, *, position=None, composition=None):
    """Import a property vs x, or vs y with a second linear composition y(x) file.

    x is absolute in µm by default. A relative position or thickness directive
    switches to x/d. Log interpolation applies to the property, never the depth.
    """
    if parameter not in _SCALE:
        raise ValueError(f"Unsupported property {parameter!r}")
    if not np.isfinite(width_um) or width_um <= 0:
        raise ValueError("Supply positive layer width in µm")
    header, x, values, log = _grading(path)
    label = header.split("\n")[-1]
    if parameter == "trap_scale" and re.search(r"/m3|m\^?-3|/m\^3", label):
        raise ValueError(
            "trap_scale is dimensionless. Normalize absolute trap densities first"
        )
    if label.endswith(("composition", "composition y")):
        raise ValueError("Use this file as the composition argument to read_grd")
    values = values * _SCALE[parameter]
    if parameter != "chi" and np.any(values < 0):
        raise ValueError("Negative grading value")
    if log:
        values = np.log(values)
    if composition is None:
        depth = _depth(header, x, width_um, position)
        knots = np.unique(np.clip(depth, 0.0, 1.0))
        result = np.interp(knots, depth, values)
    else:
        if _keyword(header, "position|thickness"):
            raise ValueError("Property vs composition cannot specify position")
        cheader, cx, y, clog = _grading(composition)
        if clog or np.any((y < 0.0) | (y > 1.0)):
            raise ValueError("Composition must be piecewise linear in [0, 1]")
        depth = _depth(cheader, cx, width_um, position)
        # Each crossing of a property knot adds a depth knot, including those
        # on a decreasing or non-monotonic composition ramp.
        extra = []
        for left, right, ya, yb in zip(depth, depth[1:], y, y[1:]):
            if ya != yb:
                hit = x[(x > min(ya, yb)) & (x < max(ya, yb))]
                extra.extend(left + (right - left) * (hit - ya) / (yb - ya))
        knots = np.unique(np.clip(np.r_[depth, extra], 0.0, 1.0))
        fraction = np.interp(knots, depth, y)
        if fraction.min() < x[0] or fraction.max() > x[-1]:
            raise ValueError("Property does not cover the composition range")
        result = np.interp(fraction, x, values)
    if log:
        result = np.exp(result)
    points = tuple(zip(knots.tolist(), result.tolist()))
    return Profile(parameter, points, kind="exponential" if log else "linear")
