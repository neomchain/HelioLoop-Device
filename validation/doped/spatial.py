"""Compare exported admittance to aggregate currents and test local conservation."""

import json

import numpy as np

from .check import HERE, NATIVE
from .illuminated import VT, half_place


def read(name):
    return json.loads((HERE / name).read_text(encoding="utf8"))


LIMITS = read("spatial_criteria.json")
HOLDOUT = read("holdout_criteria.json")


def measure(profile, sample):
    r = profile
    if (
        r.ndim != 2
        or r.shape[1] != 10
        or len(r) < 2
        or not np.isfinite(r).all()
        or np.any(np.diff(r[:, 1]) < 0)
        or r[-1, 1] <= r[0, 1]
    ):
        raise ValueError("Incomplete or unordered spatial profile")
    # The two material-side rows at an interface share a position. Keep both.
    repeated = r[:-1, 1][np.diff(r[:, 1]) == 0]
    if len(repeated) > 1 or (len(repeated) and repeated[0] not in (0.4, 4.0)):
        raise ValueError("Unexpected repeated coordinate")
    np.testing.assert_array_equal(r[:, 0], np.arange(len(r)))
    np.testing.assert_array_equal(
        r[[0, -1]], np.asarray(sample["ac_endpoints"])[:, :10]
    )
    x = r[:, 1]
    j = (r[:, 8] + 1j * r[:, 9]) / (1000 * VT)
    y = 1 / complex(*sample["cf"][-1][3:5])
    aggregates = {
        "terminal_mean": (j[0] + j[-1]) / 2,
        "node_mean": np.mean(j),
        "trapezoid_mean": np.sum(np.diff(x) * (j[1:] + j[:-1]) / 2) / (x[-1] - x[0]),
        "node_median_components": np.median(j.real) + 1j * np.median(j.imag),
    }
    if list(aggregates) != LIMITS["aggregates"]:
        raise ValueError("Unregistered convention")
    errors = {k: float(abs(v / y - 1)) for k, v in aggregates.items()}
    # Bound the distance of every pair of rounded total current rectangles.
    # Unknown resolution for a zero goes to infinity in its own component.
    vals = r[:, 2:10].reshape(len(r), 4, 2)
    radius = half_place(vals, LIMITS["current_significant_digits"])
    radius[vals == 0] = np.inf
    width = radius[:, -1]
    # Outward rounding keeps touching decimal intervals from contributing
    # a spurious positive spread due to binary conversion.
    lo = np.nextafter(
        np.nextafter(vals[:, -1], -np.inf) - np.nextafter(width, np.inf), -np.inf
    )
    hi = np.nextafter(
        np.nextafter(vals[:, -1], np.inf) + np.nextafter(width, np.inf), np.inf
    )
    gap = np.maximum(lo[:, None] - hi[None, :], lo[None, :] - hi[:, None])
    min_spread = np.max(np.linalg.norm(np.maximum(gap, 0), axis=2)) / (1000 * VT)
    sums = abs(vals[:, :3].sum(axis=1) - vals[:, -1])
    sum_bounds = radius.sum(axis=1)
    return {
        "nodes": len(r),
        "error_relative": errors,
        "all_points_max_relative": float(np.max(abs(j / y - 1))),
        "total_spread_lower_S_cm2": float(min_spread),
        "total_spread_lower_relative": float(min_spread / abs(y)),
        "rows_with_zero_current_component": int((vals == 0).any(axis=(1, 2)).sum()),
        "rows_outside_sum_bound": int(np.any(sums > sum_bounds, axis=1).sum()),
    }


def series(name):
    archive = read(name + "_native.json")
    raw = archive["samples"]
    results = {}
    with np.load(HERE / (name + "_profiles.npz"), allow_pickle=False) as z:
        if set(z.files) != set(raw):
            raise ValueError("Mismatched archive and current profiles")
        for key, s in raw.items():
            if s["cf"][-1][0] != archive["frequency_Hz"]:
                raise ValueError("Wrong frequency")
            results[key] = measure(z[key], s)
    common = []
    for mode in LIMITS["aggregates"]:
        if all(
            r["error_relative"][mode] <= LIMITS["terminal_relative_to_signed_Y"]
            for r in results.values()
        ):
            common.append(mode)
    report = {"cases": results, "common": common}
    if name == "dark":
        old = json.loads(NATIVE.read_text(encoding="utf8"))
        if (
            set(old["samples"]) != set(raw)
            or old["sha256"] != archive["sha256"]
            or old["run"]["deck_sha256"] != archive["run"]["deck_sha256"]
        ):
            raise ValueError("Holdout used different cases, installation or decks")
        report["repeat_max_absolute"] = {
            k: float(
                max(
                    np.max(abs(np.asarray(s[k]) - old["samples"][key][k]))
                    for key, s in raw.items()
                )
            )
            for k in ("cf", "ac_endpoints")
        }
        if HOLDOUT["relative_limit"] != LIMITS["terminal_relative_to_signed_Y"]:
            raise ValueError("The two study limits must match")
        report["prediction_matched"] = common == [HOLDOUT["predicted_common_aggregate"]]
    return report


def evaluate():
    return {k: series(k) for k in ("light", "dark")}


if __name__ == "__main__":
    report = evaluate()
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(
        int(
            not report["dark"]["prediction_matched"]
            or any(
                r["all_points_max_relative"] > LIMITS["terminal_relative_to_signed_Y"]
                or r["rows_outside_sum_bound"]
                for study in report.values()
                for r in study["cases"].values()
            )
        )
    )
