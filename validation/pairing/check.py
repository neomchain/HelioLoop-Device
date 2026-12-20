"""Reproduce MR281 compatibility bounds independently of any device solver.

The comparisons are conditional on the printed samples, no current overshoot
between adjacent samples and the original 100 mW/cm² definition. They are
not measurement uncertainties. Decision inequalities use decimal arithmetic on the printed inputs.
"""

import csv
import json
from decimal import Decimal as D
from hashlib import sha256
from itertools import pairwise, permutations
from pathlib import Path

HERE = Path(__file__).resolve().parent
REF = HERE.parent / "experimental"
NAMES = ("IV", "STC", "EQE")
STRESS_V = D("0.005")  # illustrative half-step on the nominal 10 mV grid
STRESS_J = D("0.0005")
STRESS_STC = D("0.00055")  # sum of half last places for 22.545 and 9.0459


def source_files():
    hashes = json.loads((REF / "sha256.json").read_text(encoding="utf-8"))
    files = {}
    for name in NAMES:
        key = f"nlr/MR281_igor_{name}.csv"
        raw = (REF / key).read_bytes()
        if sha256(raw).hexdigest() != hashes[key]:
            raise ValueError(f"Reference changed: {key}")
        files[name] = raw
    return files


def enclose(points):
    """Bound J(0), positive-voltage output power and the zero current crossing.

    V in volts and positive *delivered* J in mA/cm². For no overshoot each
    interval is contained in the rectangle spanning its endpoints. Include
    neighboring intervals in Jsc when a mathematical zero has a tiny
    floating-point voltage offset (a conservative 1e-12 V window).
    """
    points = sorted(points)
    if not points[0][0] < 0 < points[-1][0]:
        raise ValueError("Voltage zero must be bracketed")
    at_zero, roots = [], []
    upper = D(0)
    stress = D(0)
    for (v, j), (w, k) in pairwise(points):
        if v >= w:
            raise ValueError("Voltage must be strictly increasing")
        if v <= D("1e-12") and w >= -D("1e-12"):
            at_zero.extend((j, k))
        if min(j, k) <= 0 <= max(j, k):
            roots.extend((v, w))
        upper = max(upper, max(0, w) * max(0, j, k))
        stress = max(stress, max(0, w + STRESS_V) * max(0, max(j, k) + STRESS_J))
    if not roots or min(at_zero) <= 0:
        raise ValueError("Expected a generating sweep spanning open circuit")
    lower = max(v * j for v, j in points if v >= 0)
    return {
        "points": len(points),
        "Jsc_mA_cm2": (min(at_zero), max(at_zero)),
        "Voc_V": (min(roots), max(roots)),
        "Pmp_mW_cm2": (lower, upper),
        "illustrative_power_ceiling_mW_cm2": stress,
    }


def separation(bounds, target):
    """Smallest absolute error compatible with a closed interval."""
    low, high = bounds
    return max(low - target, target - high, D(0))


def report():
    files = source_files()
    rows = {k: list(csv.reader(v.decode().splitlines())) for k, v in files.items()}
    stc = {r[0]: tuple(D(x) for x in r[2:4]) for r in rows["STC"][3:]}
    labels = rows["STC"][1][2:4]
    limits = json.loads(
        (REF / "criteria.json").read_text(encoding="utf-8"), parse_float=D
    )["four_terminal"]
    header, *samples = rows["IV"]
    if len(header) % 2 or any(len(r) != len(header) for r in samples):
        raise ValueError("Incomplete IV columns")
    traces = {}
    for i in range(0, len(header), 2):
        name = header[i].removeprefix("v_")
        if header[i + 1] != "i_" + name or name in traces:
            raise ValueError("IV labels do not define distinct voltage/current pairs")
        traces[name] = enclose(
            [(D(r[i]), -D(r[i + 1])) for r in samples if r[i] or r[i + 1]]
        )
    if stc["eta"] != stc["pmp"]:
        raise ValueError("Expected numerical equality at 100 mW/cm²")
    target = sum(stc["eta"])

    def pair(top, bottom):
        t, b = traces[top], traces[bottom]
        power = tuple(x + y for x, y in zip(t["Pmp_mW_cm2"], b["Pmp_mW_cm2"]))
        js = [
            separation(trace["Jsc_mA_cm2"], j) for trace, j in zip((t, b), stc["jsc"])
        ]
        vs = [separation(trace["Voc_V"], v) for trace, v in zip((t, b), stc["voc"])]
        return {
            "top": top,
            "bottom": bottom,
            "Pmp_mW_cm2": power,
            "min_error": {
                "PCE_pp": separation(power, target),
                "max_Jsc_mA_cm2": max(js),
                "max_Voc_V": max(vs),
            },
        }

    # Alternative labels are adversarial possibilities, never substitutions.
    all_pairs = [pair(a, b) for a, b in permutations(traces, 2)]
    primary = pair("aperture", "5BL")
    ceiling = sum(
        traces[k]["illustrative_power_ceiling_mW_cm2"] for k in ("aperture", "5BL")
    )
    bottom_voc_gap = separation(traces["5BL"]["Voc_V"], stc["voc"][1])

    # A common positive scale (e.g. output current to area-normalized
    # density) would have to satisfy both short-circuit limits. Keep the
    # actual decision division-free by cross-multiplying the endpoints.
    jtol = limits["max_Jsc_mA_cm2"]
    jt, jb = stc["jsc"]
    tlo, thi = traces["aperture"]["Jsc_mA_cm2"]
    blo, bhi = traces["5BL"]["Jsc_mA_cm2"]
    intervals = [
        ((jt - jtol) / thi, (jt + jtol) / tlo),
        ((jb - jtol) / bhi, (jb + jtol) / blo),
    ]

    def scale_excluded(p):
        a, z = traces[p["top"]]["Jsc_mA_cm2"]
        b, y = traces[p["bottom"]]["Jsc_mA_cm2"]
        return (jt + jtol) * y < (jb - jtol) * a or (jb + jtol) * z < (jt - jtol) * b

    eligible = [
        p for p in all_pairs if p["min_error"]["max_Voc_V"] <= limits["max_Voc_V"]
    ]
    return {
        "stc_labels": labels,
        "stc_sum_percent": target,
        "traces": traces,
        "primary": primary,
        "illustrative_primary_stress": {
            "voltage_radius_V": STRESS_V,
            "current_radius_mA_cm2": STRESS_J,
            "stc_sum_radius_pp": STRESS_STC,
            "power_ceiling_mW_cm2": ceiling,
            "min_PCE_error_pp": max(D(0), target - STRESS_STC - ceiling),
        },
        "bottom_Voc_min_gap_V": bottom_voc_gap,
        "scale_intervals_for_Jsc": intervals,
        "common_scale_excluded": scale_excluded(primary),
        "voc_and_common_scale_Jsc_candidates": sum(
            not scale_excluded(p) for p in eligible
        ),
        "ordered_distinct_pairs": len(all_pairs),
        "pair_diagnostics": {
            k: {
                "limit": limits[k],
                "minimum_over_pairs": min(p["min_error"][k] for p in all_pairs),
                "possible_pairs": sum(
                    p["min_error"][k] <= limits[k] for p in all_pairs
                ),
            }
            for k in primary["min_error"]
        },
        "primary_misses": [k for k, x in primary["min_error"].items() if x > limits[k]],
    }


if __name__ == "__main__":
    result = report()
    print(json.dumps(result, default=str, indent=2))
    raise SystemExit(int(bool(result["primary_misses"])))
