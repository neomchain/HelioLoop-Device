"""Compare paired meshes, independent solutions and unchanged native currents."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..audit import CASES, LIMITS
from .grid import digest, gates
from .reference import HERE, PLAN, REPEAT, contrast, repeat

MESH = LIMITS["mesh"]


def compare(a, b, mid=None):
    delta = contrast(a, b)
    if mid is not None:
        delta["J04_A_cm2"] = abs(a[mid] - b[mid])
    delta["pass"] = bool(
        delta["short_A_cm2"] <= MESH["Jsc_change_A_cm2"]
        and delta["end_relative"] <= MESH["J078_relative_change"]
        and (mid is None or delta["J04_A_cm2"] <= MESH["J04_change_A_cm2"])
    )
    return delta


def inspect_reference(runs, voltage):
    expected = PLAN["collocation_residual"].copy()
    if not repeat(runs[0]["points"], runs[1]["points"])["pass"]:
        expected.append(REPEAT["residual"])
    if [r["requested"] for r in runs] != expected:
        raise ValueError("Missing collocation refinement")
    ok = True
    for i, r in enumerate(runs):
        points = r["points"]
        if [p["voltage_V"] for p in points] != [0, voltage]:
            raise ValueError("Collocation bias mismatch")
        if not all(
            0 <= p["max_rms_residual"] <= r["requested"]
            and 0 <= p["bc_residual"] <= 1e-9
            and 0 < p["minimum_cm3"] < np.inf
            and 0 <= p["spread_A_cm2"] <= PLAN["max_current_spread_A_cm2"]
            and np.isfinite(p["current_A_cm2"])
            for p in points
        ):
            ok = False
        if i:
            check = repeat(runs[i - 1]["points"], points)
            if check != r["repeat"]:
                raise ValueError("Inconsistent tolerance comparison")
            ok = ok and check["pass"]
    return ok


def evaluate(name, grid, ref):
    folder = HERE.parent / "data" / name
    hashes = {
        f: digest(folder / f) for f in ("native.npz", "reflected.npz", "project.json")
    }
    if hashes != grid["sha256_text_LF"]:
        raise ValueError("Original control inputs have changed")
    with np.load(folder / "native.npz") as raw:
        v, j = raw["iv"].T
    j = j * 1e-3
    peak = np.max(abs(j))
    if j.shape != (40,) or v[0] != 0 or j[-1] != peak:
        raise ValueError("Unrecognized native sweep")
    mid = None
    if name.startswith("silicon"):
        (mid,) = np.flatnonzero(v == 0.4)
        if v[-1] != 0.78:
            raise ValueError("Expected silicon mesh probes")
    out = {}
    all_pass = True
    for mode in PLAN["conventions"]:
        runs = grid[mode]
        if [r["cells_per_layer"] for r in runs] != PLAN["cells_per_layer"]:
            raise ValueError("Missing mesh")
        ok = inspect_reference(ref[mode], v[-1])
        changes = []
        curves = []
        for r in runs:
            values = np.array(r["current_A_cm2"])
            if values.shape != j.shape or not np.isfinite(values).all():
                raise ValueError("Complete finite currents required")
            peak_error = max(abs(values - j)) / peak
            if peak_error != r["errors"]["max_current_over_peak"]:
                raise ValueError("Inconsistent current discrepancy")
            checks = gates(name, r["errors"], r["ac_eqe_errors"])
            if not all(r[k] == value for k, value in checks.items()):
                raise ValueError("Inconsistent gate classifications")
            if not r["dc_pass"] or r["regression_failures"] or r["target_failures"]:
                all_pass = False
            if curves:
                changes.append(compare(curves[-1], values, mid))
            curves.append(values)
        endpoints = []
        for run in ref[mode][1:]:
            bvp = [p["current_A_cm2"] for p in run["points"]]
            endpoints.append(
                {
                    "requested": run["requested"],
                    "fine_vs_collocation": compare(values, bvp),
                    "collocation_minus_native_at_short_A_cm2": bvp[0] - j[0],
                    "collocation_minus_native_at_end_over_peak": (bvp[-1] - j[-1])
                    / peak,
                }
            )
        out[mode] = {
            "dc_pass_by_grid": [r["dc_pass"] for r in runs],
            "mesh": changes,
            "repeat_all_pass": ok,
            "comparisons": endpoints,
        }
        all_pass = (
            all_pass
            and ok
            and all(c["pass"] for c in changes)
            and all(row["fine_vs_collocation"]["pass"] for row in endpoints)
        )
    si, legacy = (
        [np.array(r["current_A_cm2"]) for r in grid[mode]]
        for mode in PLAN["conventions"]
    )
    thermal = np.array(si) - np.array(legacy)
    out["SI_minus_legacy_at_end_over_peak"] = (thermal[:, -1] / peak).tolist()
    out["mesh_change_in_thermal_shift_max_over_peak"] = (
        np.max(abs(np.diff(thermal, axis=0)), axis=1) / peak
    ).tolist()
    out["all_pass"] = all_pass
    return out


def report(grid_path=HERE / "grid.json", reference_path=HERE / "reference.json"):
    grid, ref = (
        json.loads(f.read_text(encoding="utf-8-sig"))
        for f in (grid_path, reference_path)
    )
    if (
        set(grid) != set(CASES)
        or set(ref) != set(CASES)
        or tuple(PLAN["cases"]) != CASES
    ):
        raise ValueError("Incomplete case list")
    return {name: evaluate(name, grid[name], ref[name]) for name in CASES}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=Path, default=HERE / "grid.json")
    parser.add_argument("--reference", type=Path, default=HERE / "reference.json")
    args = parser.parse_args()
    data = report(args.grid, args.reference)
    print(json.dumps(data, indent=2, allow_nan=False))
    raise SystemExit(int(not all(v["all_pass"] for v in data.values())))
