"""Read-only consistency bounds on the two published stages.

Positive delivered I in mA/cm², V in volts. No terminal data are fitted.
"""

import itertools
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar

from helioloop_device.tandem import series_curve

from .check import LIMITS, PUBLISHED, compare

ROOT = Path(__file__).resolve().parent
CRITERIA = json.loads((ROOT / "criteria.json").read_text())["reconstruction"]


def source():
    raw = np.genfromtxt(
        ROOT / "JV_Top_and_ bottom_subcell.csv",
        delimiter=",",
        skip_header=3,
        usecols=(1, 2, 5, 6),
        encoding="utf-8-sig",
    )
    branches = []
    for pair in np.hsplit(raw, 2):
        v, q = pair[np.isfinite(pair).all(axis=1)][::-1].T
        if np.any(np.diff(q) <= 0) or np.any(np.diff(v) >= 0):
            raise ValueError("All branches must be strictly monotone")
        branches.append((q, v))
    voltage, current = np.loadtxt(ROOT / "JV_tandem_interpolated.txt", skiprows=3).T
    return branches, current, voltage


def envelope(q, v, x):
    """Conservative V bounds at exact delivered currents x.

    Adjacent samples whose I uncertainty overlaps x are bypassed. For the
    curved envelopes stop using slope bounds at the first observed violation
    of the sign of the nominal divided differences. Outside that region use
    only monotonicity, which remains valid over the whole data set.
    """
    di = CRITERIA["current_roundoff_mA_cm2"]
    dv = CRITERIA["voltage_roundoff_V"]
    if np.any(np.diff(q) <= 2 * di):
        raise ValueError("Ambiguous branch ordering")
    l = np.searchsorted(q + di, x, side="right") - 1
    r = np.searchsorted(q - di, x, side="left")
    if np.min(l) < 0 or np.max(r) >= len(q):
        raise ValueError("Requested current outside guaranteed coverage")
    monotone = v[l] + dv
    lower = v[r] - dv
    concave = monotone.copy()
    curved = monotone.copy()
    first = np.diff(v) / np.diff(q)
    second = np.diff(first) / (q[2:] - q[:-2])
    third = np.diff(second) / (q[3:] - q[:-3])
    stop2 = next(iter(np.flatnonzero(second > 0) + 2), len(q))
    stop3 = min(stop2, next(iter(np.flatnonzero(third > 0) + 3), len(q)))
    # A concave inverse IV cannot rise above a secant extended beyond
    # either endpoint. Take the least restrictive slope under rounding.
    mask = (l > 0) & (r < stop2)
    a = l[mask]
    g = (v[a] - v[a - 1] + 2 * dv) / (q[a] - q[a - 1] + 2 * di)
    concave[mask] = np.minimum(concave[mask], v[a] + dv + g * (x[mask] - q[a] - di))
    mask = r + 1 < stop2
    b = r[mask]
    g = (v[b + 1] - v[b] - 2 * dv) / (q[b + 1] - q[b] - 2 * di)
    concave[mask] = np.minimum(concave[mask], v[b] + dv + g * (x[mask] - q[b] - di))
    # Negative third derivative implies V(x) <= its quadratic interpolant
    # on [l,r] through the nodes (l,r,r+1). Bound the chord and the
    # nonnegative curvature increment separately, allowing input rounding.
    mask = r + 1 < stop3
    a, b, z = l[mask], r[mask], x[mask]
    span = q[b] - q[a]
    t_min = (z - q[a] - di) / span
    chord = v[a] + dv + t_min * (v[b] - v[a])
    slope_left = (v[b] - v[a] + 2 * dv) / (span + 2 * di)
    slope_right = (v[b + 1] - v[b] - 2 * dv) / (q[b + 1] - q[b] - 2 * di)
    k = np.maximum(0.0, slope_left - slope_right) / (q[b + 1] - q[a] - 2 * di)
    curved[mask] = chord + k * (z - q[a] + di) * (q[b] - z + di)
    return np.vstack([lower, monotone, concave, np.minimum(curved, concave)])


def branch_peak(q, v):
    """Exact max of I*V(I) over each affine segment in positive delivered current."""
    if not q[0] <= 0 < q[-1]:
        raise ValueError("Incomplete positive-current range")
    r = -np.diff(v) / np.diff(q)
    a = v[:-1] + r * q[:-1]
    i = np.clip(a / (2 * r), q[:-1], q[1:])
    return float(np.max(np.where(i >= 0, i * (a - r * i), 0.0)))


def diagnose():
    branches, q, v = source()
    # Independent linear inverse at the original queries instead of
    # interpolating the composed curve. Test equality on all 30 samples.
    direct = sum(np.interp(q, i, u) for i, u in branches)
    built = series_curve([np.column_stack([u, -i * 1e-3])[::-1] for i, u in branches])
    actual = np.interp(-q * 1e-3, built[:, 1], built[:, 0])
    discrepancy = float(np.max(abs(direct - actual)))
    if discrepancy > CRITERIA["direct_interpolation_max_V"]:
        raise ArithmeticError("Series knot assembly inconsistent with direct queries")

    # An upper bound over each current interval [a,b] is b*max(V(a),0).
    # The physically accessible limit cannot exceed the smaller branch's
    # largest delivered current in the common measured domain. For the last
    # interval use the upper rounding edge and request V only at its left edge.
    di = CRITERIA["current_roundoff_mA_cm2"]
    # Independent trackers relax the common-current constraint. For
    # decreasing affine branches shifting all knots right and up gives an
    # upper envelope, even if each measured coordinate rounds separately.
    du = CRITERIA["voltage_roundoff_V"]
    independent = [branch_peak(i, u) for i, u in branches]
    ceiling = sum(branch_peak(i + di, u + du) for i, u in branches)
    endpoint = min(i[-1] for i, _ in branches)
    bins = np.r_[np.arange(0.0, endpoint - di, 0.001), endpoint + di]
    grid = bins[:-1]
    values = sum(envelope(i, u, grid) for i, u in branches)
    maxima = np.max(bins[1:] * np.maximum(values[1:], 0), axis=1)
    # Stage 7 has a 0.001 mA/cm² grid precision. Also report one
    # precision-independent contradiction with a much broader interval.
    half = CRITERIA["stage7_current_roundoff_mA_cm2"]
    dv = CRITERIA["stage7_voltage_roundoff_V"]
    lo = sum(envelope(i, u, q + half)[0] for i, u in branches)
    hi = sum(envelope(i, u, q - half)[1] for i, u in branches)
    inconsistent = (v + dv < lo) | (v - dv > hi)
    worst = int(np.argmax(abs(direct - v)))
    coarse = 0.05
    witness_min = sum(
        envelope(i, u, np.array([q[worst] + coarse]))[0, 0] for i, u in branches
    )
    slopes = np.diff(v) / np.diff(q)
    k = int(np.argmax(q * v))
    pchip = [PchipInterpolator(i, u) for i, u in branches]

    def negative_power(x):
        return -x * sum(float(f(x)) for f in pchip)

    breaks = np.unique(np.concatenate([i for i, u in branches]))
    breaks = breaks[(breaks > 0) & (breaks < endpoint)]
    edges = np.r_[0.0, breaks, endpoint]
    optima = [
        minimize_scalar(
            negative_power, bounds=(a, b), method="bounded", options={"xatol": 1e-12}
        ).fun
        for a, b in itertools.pairwise(edges)
    ]
    power_pchip = -min(optima + [negative_power(x) for x in edges])
    result = compare()
    result.update(
        {
            "interpolator_crosscheck_max_V": discrepancy,
            "stage7_sampled_peak": {
                "J_mA_cm2": float(q[k]),
                "V": float(v[k]),
                "PCE_percent": float(q[k] * v[k]),
            },
            "stage7_slope_interval_at_peak": slopes[k - 1 : k + 1].tolist(),
            "stage7_monotone_conflicts_at_printed_grid_mA_cm2": q[
                inconsistent
            ].tolist(),
            "largest_voltage_residual": {
                "J_mA_cm2": float(q[worst]),
                "published_V": float(v[worst]),
                "direct_V": float(direct[worst]),
                "monotone_interval_V": [float(lo[worst]), float(hi[worst])],
                "even_allowing_0.05_mA_cm2_min_V": float(witness_min),
            },
            "linear_at_stage7_peak_V": float(direct[k]),
            "linear_independent_peaks_mW_cm2": independent,
            "linear_independent_PCE_ceiling_with_roundoff_percent": ceiling,
            "shape_preserving_PCHIP_PCE_percent": float(power_pchip),
            "required_minimum_PCE_percent": PUBLISHED["PCE_percent"]
            - LIMITS["PCE_percent"],
            "PCE_upper_bounds_percent": dict(
                zip(
                    (
                        "monotone",
                        "locally_concave",
                        "locally_concave_and_nonpositive_third_derivative",
                    ),
                    maxima.tolist(),
                )
            ),
        }
    )
    return result


if __name__ == "__main__":
    print(json.dumps(diagnose(), indent=2, allow_nan=False))
