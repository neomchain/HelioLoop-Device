"""Independent interventions on reference selector, direction, flux and grid."""

import json

import numpy as np

from .check import HERE
from .mesh_probe import experiments
from .spatial import measure, read

PLAN = read("mesh_criteria.json")


def relative(a, b):
    largest = np.maximum(abs(a), abs(b))
    if np.any(largest == 0):
        raise ValueError("Relative signal is undefined")
    return float(np.max(abs(a - b) / largest))


def evaluate():
    record = read("mesh_native.json")
    raw = record["samples"]
    if record["frequency_Hz"] != 100000 or set(raw) != {
        job[0] for job in experiments()
    }:
        raise ValueError("Wrong mesh study")
    profiles = {}
    currents = {}
    admittance = {}
    with np.load(HERE / "mesh_profiles.npz", allow_pickle=False) as archive:
        if set(archive.files) != set(raw):
            raise ValueError("Mesh and measurement keys differ")
        for label, p, _, mirror, bias in experiments():
            s = raw[label]
            fixed = label[1] == "1"
            if (fixed, mirror, bias, p.spectrum[0][1] / 3.2e17) != (
                s["fixed_mesh"],
                s["mirror"],
                s["bias_setting"],
                s["flux_fraction"],
            ):
                raise ValueError("Unexpected case configuration")
            cf = np.asarray(s["cf"])
            ac = archive[label]
            dc = np.asarray(s["dc_endpoints"])
            np.testing.assert_array_equal(ac[[0, -1], :2], dc[:, :2])
            np.testing.assert_array_equal(
                dc[:, 8], [-1e16, 1e17] if mirror else [1e17, -1e16]
            )
            np.testing.assert_allclose(
                cf[:, 0], np.logspace(3, 5, 5), atol=0, rtol=1e-8
            )
            x = dc[:, 1]
            generation = (
                p.spectrum[0][1]
                * p.layers[0].alpha
                * np.exp(-x * p.layers[0].alpha * 1e-4)
            )
            np.testing.assert_allclose(
                dc[:, 7], generation[::-1] if mirror else generation, rtol=1e-8, atol=0
            )
            y = 1 / complex(*cf[-1, 3:5])
            currents[label] = dc[:, 6]
            admittance[label] = y
            profile = measure(ac, s)
            widths = abs(ac[[1, -2], 1] - x)
            np.testing.assert_array_equal(
                ac[[1, -2], 1], np.asarray(s["dc_adjacent"])[:, 0]
            )
            profile.update(widths_um=widths.tolist(), Y_S_cm2=[y.real, y.imag])
            profiles[label] = profile
    pairs = {}
    for index, factor in enumerate(("mesh", "mirror", "selector", "flux"), start=1):
        rows = {}
        for key in sorted(raw):
            if key[index] == "1":
                continue
            other = key[:index] + "1" + key[index + 1 :]
            r = relative(admittance[key], admittance[other])
            item = {"Y_relative": r, "other": other}
            if factor != "flux":
                item["passed"] = r <= PLAN["relative_Y_limit"]
            if factor == "selector":
                dc_delta = relative(currents[key], -currents[other])
                item.update(
                    reversed_DC_relative=dc_delta,
                    DC_pass=dc_delta <= PLAN["dc_sign_pair_relative_limit"],
                )
            rows[key] = item
        pairs[factor] = rows
    limit = PLAN["relative_spatial_and_aggregate_limit"]
    tests = {
        key: all(r["passed"] for r in pairs[key].values())
        for key in ("mesh", "mirror", "selector")
    }
    tests.update(
        dc_orientation=all(r["DC_pass"] for r in pairs["selector"].values()),
        node_mean=all(
            r["error_relative"]["node_mean"] <= limit for r in profiles.values()
        ),
        all_points=all(
            r["all_points_max_relative"] <= limit for r in profiles.values()
        ),
    )
    return {"profiles": profiles, "pairs": pairs, "tests": tests}


if __name__ == "__main__":
    report = evaluate()
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(int(not all(report["tests"].values())))
