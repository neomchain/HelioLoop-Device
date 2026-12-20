"""Independent decimal review of signed measurements, see docs/MeshReview.md."""

import json
from decimal import Decimal as D
from decimal import localcontext
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "validation" / "doped"
VT_MV = D("25.9")
PAIR_LIMIT = D("1e-4")
POSITION_LIMIT = D("1e-6")


def load():
    def read(name):
        return json.loads((ROOT / f"mesh_{name}.json").read_text(encoding="utf-8"))

    plan = read("criteria")
    assert D(str(plan["relative_Y_limit"])) == PAIR_LIMIT
    assert D(str(plan["relative_spatial_and_aggregate_limit"])) == POSITION_LIMIT
    assert D(str(plan["dc_sign_pair_relative_limit"])) == POSITION_LIMIT
    archive = read("native")
    assert archive["frequency_Hz"] == 100000
    return archive["samples"], read("results")


def norm(x, y):
    return (x * x + y * y).sqrt()


def half(x, digits):
    assert x != 0
    return D(5).scaleb(x.adjusted() - digits)


def impedance(s):
    f, c, g, x, y = map(D, map(str, s["cf"][-1]))
    assert f == 100000 and y * c < 0 and x * g > 0
    return x, y, norm(half(x, 9), half(y, 9))


def compare(a, b):
    x, y, u = a
    z, w, v = b
    na, nb = norm(x, y), norm(z, w)
    delta = norm(x - z, y - w)
    return (
        max(D(0), delta - u - v) / max(na + u, nb + v),
        delta / max(na, nb),
        (delta + u + v) / max(na - u, nb - v),
    )


def envelope(values):
    return tuple(max(column) for column in zip(*values))


def match(value, archive):
    assert abs(float(value) - archive) <= 1e-12


def test_mesh_signed_pairs():
    raw, reference = load()
    expected = {"m" + "".join(flags) for flags in product("01", repeat=4)}
    assert raw.keys() == expected
    for label, s in raw.items():
        fixed, mirror, reverse, dim = map(int, label[1:])
        assert s["case"] == "silicon"
        assert s["fixed_mesh"] == bool(fixed)
        assert s["mirror"] == bool(mirror)
        assert s["bias_setting"] == (-1 if reverse else 1)
        assert s["flux_fraction"] == 1 / (8**dim)
        g0 = 3.2e21 / 8**dim
        dc = np.array(s["dc_endpoints"])[:: 1 - 2 * mirror]
        np.testing.assert_array_equal(dc[:, 8], [1e17, -1e16])
        np.testing.assert_allclose(dc[:, 7], [g0, g0 * np.exp(-4.4)], atol=0, rtol=1e-8)
        zr, zi, _ = impedance(s)
        y = reference["profiles"][label]["Y_S_cm2"]
        np.testing.assert_allclose(
            y, [float(v / (zr * zr + zi * zi)) for v in (zr, -zi)], rtol=1e-13, atol=0
        )
    with localcontext() as ctx:
        ctx.prec = 48
        for i, factor in enumerate(("mesh", "mirror", "selector", "flux"), start=1):
            observed = []
            for a in sorted(k for k in expected if k[i] == "0"):
                b = a[:i] + "1" + a[i + 1 :]
                recorded = reference["pairs"][factor][a]
                assert recorded["other"] == b
                bounds = compare(impedance(raw[a]), impedance(raw[b]))
                match(bounds[1], recorded["Y_relative"])
                observed.append(bounds)
                if factor != "flux":
                    assert recorded["passed"] == (bounds[1] <= PAIR_LIMIT)
                if factor in ("mesh", "mirror"):
                    assert bounds[0] > PAIR_LIMIT
                if factor == "selector":
                    assert bounds[2] <= PAIR_LIMIT
                print(
                    factor, a, "relative min, central, max", tuple(map(float, bounds))
                )
            print(
                factor,
                "robust passes, failures, positive differences",
                sum(x[2] <= PAIR_LIMIT for x in observed),
                sum(x[0] > PAIR_LIMIT for x in observed),
                sum(x[0] > 0 for x in observed),
            )


def test_dc_sign():
    raw, reference = load()
    for a, recorded in reference["pairs"]["selector"].items():
        b = recorded["other"]
        results = []
        for j in (4, 5, 6):
            sides = []
            for left, right in zip(
                raw[a]["dc_endpoints"], raw[b]["dc_endpoints"], strict=True
            ):
                x, y = D(str(left[j])), D(str(right[j]))
                assert x * y < 0
                sides.append(compare((x, D(0), half(x, 9)), (-y, D(0), half(y, 9))))
            results.append(envelope(sides))
        match(results[-1][1], recorded["reversed_DC_relative"])
        assert recorded["DC_pass"] == (results[-1][1] <= POSITION_LIMIT)
        print(
            a,
            "n,p,total sign-reversed min, central, max",
            np.array(results, float).tolist(),
        )
        assert all(values[2] <= POSITION_LIMIT for values in results)


def error(imp, current):
    x, y, u = imp
    r, i, s, t = current
    discrepancy = norm(x * r - y * i - VT_MV, y * r + x * i)
    radius = norm(s, t)
    bound = norm(x, y) * radius + norm(r, i) * u + radius * u
    return (
        max(D(0), discrepancy - bound) / VT_MV,
        discrepancy / VT_MV,
        (discrepancy + bound) / VT_MV,
    )


def integer_spread(currents):
    """Exact integer last-place intervals before the final Euclidean norm."""
    place = min(d.as_tuple().exponent for row in currents for d in row)
    scaled = np.array(
        [[int(x.scaleb(-place)) for x in row] for row in currents], dtype=np.int64
    )
    centers, widths = scaled[:, :2], scaled[:, 2:]
    low, high = centers - widths, centers + widths
    gaps = np.maximum(
        low[:, None, :] - high[None, :, :], low[None, :, :] - high[:, None, :]
    )
    gaps = np.maximum(gaps, 0)
    return np.hypot(gaps[:, :, 0], gaps[:, :, 1]).max() * 10.0**place


def test_profile_precision():
    raw, reference = load()
    with localcontext() as ctx, np.load(ROOT / "mesh_profiles.npz") as profiles:
        ctx.prec = 48
        assert set(profiles) == raw.keys()
        for key, s in raw.items():
            p = profiles[key]
            record = reference["profiles"][key]
            assert len(p) == record["nodes"] == s["nodes"]
            np.testing.assert_array_equal(p[:, 0], np.arange(len(p)))
            np.testing.assert_array_equal(
                p[[0, -1]], np.asarray(s["ac_endpoints"])[:, :10]
            )
            steps = np.diff(p[:, 1])
            assert np.all(steps >= 0)
            np.testing.assert_array_equal(
                p[:-1, 1][steps == 0], [4.0 if s["mirror"] else 0.4]
            )
            np.testing.assert_array_equal(steps[[0, -1]], record["widths_um"])
            np.testing.assert_array_equal(
                p[[1, -2], 1], np.array(s["dc_adjacent"])[:, 0]
            )
            currents = []
            misses = 0
            for row in p:
                values = [D(str(v)) for v in row[2:10]]
                radii = [half(v, 7) for v in values]
                if any(
                    abs(sum(values[k:6:2]) - values[6 + k]) > sum(radii[k::2])
                    for k in (0, 1)
                ):
                    misses += 1
                currents.append((*values[-2:], *radii[-2:]))
            assert misses == record["rows_outside_sum_bound"]
            z = impedance(s)
            individual = envelope([error(z, j) for j in currents])
            average = error(z, [sum(v) / len(p) for v in zip(*currents)])
            spread = integer_spread(currents) * float(norm(*z[:2]) / VT_MV)
            match(individual[1], record["all_points_max_relative"])
            match(average[1], record["error_relative"]["node_mean"])
            match(spread, record["total_spread_lower_relative"])
            assert average[2] <= POSITION_LIMIT
            assert not misses
            if s["mirror"]:
                assert individual[2] <= POSITION_LIMIT
            else:
                assert individual[0] > POSITION_LIMIT
                assert spread > 2 * float(POSITION_LIMIT)
            print(
                key,
                len(p),
                "mean bounds",
                tuple(map(float, average)),
                "spatial bounds",
                tuple(map(float, individual)),
                "spread",
                spread,
                "sum failures",
                misses,
            )


def test_offline_factorial_replay():
    from validation.doped.mesh import evaluate

    _, reference = load()
    actual = evaluate()
    assert actual["tests"] == reference["tests"]
    for key, row in actual["profiles"].items():
        np.testing.assert_allclose(
            row["Y_S_cm2"], reference["profiles"][key]["Y_S_cm2"], rtol=1e-13, atol=0
        )
