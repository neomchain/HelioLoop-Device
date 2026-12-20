"""Independent checks and exploratory diagnostics for docs/IlluminatedReview.md."""

import json
from dataclasses import replace
from decimal import Decimal as D
from decimal import localcontext
from itertools import pairwise, product
from pathlib import Path
from statistics import median

import numpy as np

from validation.doped.check import invert
from validation.doped.illuminated import infer, uncertainty
from validation.native import cases

SI = D("1.602176634e-19")
FOUR_DIGITS = 1.602e-19
ARCHIVE = Path(__file__).resolve().parents[1] / "validation/doped/light_native.json"


def equilibrium(layer):
    """Signed roots of neutrality in high precision."""
    fixed = D(str(layer.doping))
    square = (
        D(str(layer.nc)) * D(str(layer.nv)) * (-D(str(layer.eg)) / D(".0259")).exp()
    )
    total = (fixed**2 + 4 * square).sqrt()
    return [(total + fixed) / 2, (total - fixed) / 2]


def fixtures():
    samples = json.loads(ARCHIVE.read_text(encoding="utf-8"))["samples"]
    names = set()
    for idx, (name, p) in enumerate(cases()):
        for mirror in (0, 1):
            label = f"z{idx}m{mirror}"
            names.add(label)
            sample = samples[label]
            assert sample["case"] == name and sample["mirror"] == bool(mirror)
            step = 1 - 2 * mirror
            with localcontext() as ctx:
                ctx.prec = 80
                c0 = [equilibrium(layer) for layer in p.layers[::step]]
            speeds = np.array([p.left_contact, p.right_contact])[::step]
            dc = np.array(sample["dc_endpoints"])
            ac = np.array(sample["ac_endpoints"])
            yield label, sample, dc, ac, c0, speeds
    assert names == samples.keys()


def test_different_surface_and_target_derivatives():
    c0 = np.array([[4e12, 1e15], [5e11, 8e16]])
    c = c0 * [[3.8, 0.23], [7.5, 0.94]]
    speeds = np.array([[1.3e4, 1e7], [2.2e5, 3.7e3]])
    reservoir = np.array([[0.8 + 0.6j, 0.3 - 0.17j], [-0.28 + 0.5j, 1.03 + 0.02j]])
    rows = np.zeros((2, 16))
    rows[:, 6:8] = [[-0.89, 2.1], [0.97, -3.2]]
    rows[:, 10:16] = [
        [0.7, 0.24, 0.19, 0.25, -0.64, 0.03],
        [-0.68, 0.73, 0.08, 0.67, 0.59, -0.56],
    ]
    with localcontext() as ctx:
        ctx.prec = 72
        for (i, j), e in np.ndenumerate(reservoir):
            charge = (-1, 1)[j]
            normal = (-1, 1)[i]
            for k, target in enumerate((e.real, e.imag)):
                psi = D(str(rows[i, 10 + k]))
                chemical = D(str(rows[i, 12 + 2 * j + k]))
                pair = []
                for step in (D("1e-13"), D("-1e-13")):
                    surface = (
                        D(str(c[i, j])) * (-step * charge * (psi + chemical)).exp()
                    )
                    metal = (
                        D(str(c0[i, j]))
                        * (-step * charge * (psi + D(str(target)))).exp()
                    )
                    flux = D(str(speeds[i, j])) * (surface - metal)
                    pair.append(1000 * SI * charge * normal * flux)
                rows[i, 2 + 2 * j + k] = (pair[0] - pair[1]) / D("2e-13")
    rows[:, 8:10] = rows[:, 2:8].reshape(2, 3, 2).sum(axis=1)
    result = infer(c, c0, speeds, rows)
    np.testing.assert_allclose(result, reservoir, rtol=0, atol=1e-11)
    print("synthetic complex amplitude maximum", abs(result - reservoir).max())


def half(x, digits):
    assert x
    return D("0.5").scaleb(x.adjusted() + 1 - digits)


def component(density, c0, speed, current, potential, surface, i, j):
    """Infer reservoir population change per component, then its drive."""
    charge = (-1, 1)[j]
    normal = (-1, 1)[i]
    rate = 1000 * SI * D(str(speed))

    def solve(c, a, v, f):
        outward = normal * charge * a / rate
        change = -charge * c * (v + f) - outward
        return -charge * change / c0 - v

    values = [D(str(x)) for x in (density, current, potential, surface)]
    nominal = solve(*values)
    widths = [half(values[0], 9), half(values[1], 7), D("5e-7"), D("5e-7")]
    corners = product(*[(x - w, x + w) for x, w in zip(values, widths)])
    delta = max(abs(solve(*pt) - nominal) for pt in corners)
    scale = max(
        D(1),
        abs(values[0] * (values[2] + values[3]) / c0),
        abs(values[1] / (rate * c0)),
    )
    return float(nominal), float(delta), float(scale)


def test_paired_contact_inverse_and_corners():
    largest = 0
    enclosure = 0
    for key, _, dc, ac, c0, speeds in fixtures():
        c = dc[:, 2:4]
        eq = np.asarray(c0, float)
        nominal = infer(c, eq, speeds, ac)
        radii, complete = uncertainty(c, eq, speeds, ac)
        assert np.all(complete)
        with localcontext() as ctx:
            ctx.prec = 80
            for (i, j), value in np.ndenumerate(nominal):
                amplitudes, deviations, scales = zip(
                    *[
                        component(
                            c[i, j],
                            c0[i][j],
                            speeds[i, j],
                            ac[i, 2 + 2 * j + k],
                            ac[i, 10 + k],
                            ac[i, 12 + 2 * j + k],
                            i,
                            j,
                        )
                        for k in (0, 1)
                    ]
                )
                largest = max(largest, abs(value - complex(*amplitudes)) / max(scales))
                enclosure = max(enclosure, np.hypot(*deviations) / radii[i, j])
        if key == "z2m0":
            p = replace(
                dict(cases())["silicon-dark"], statistics_convention="legacy-25.9mV"
            )
            np.testing.assert_allclose(
                infer(eq, eq, speeds, ac),
                invert(p, (None, None), ac),
                rtol=0,
                atol=1e-11,
            )
    print(
        "maximum inverse error over scale and largest corner/radius", largest, enclosure
    )
    assert largest <= 5e-12
    assert enclosure <= 1 + 1e-12


def test_dc_boundary_and_first_face():
    apparent = []
    for key, sample, dc, _, c0, speeds in fixtures():
        if sample["case"] == "silicon-dark":
            np.testing.assert_array_equal(dc[:, 4:6], 0)
            continue
        eq = np.array(c0, float)
        c, measured = dc[:, 2:4], dc[:, 4:6]
        adjacent = np.array(sample["dc_adjacent"])
        np.testing.assert_array_equal(adjacent[:, 1], dc[:, 7])
        width = abs(adjacent[:, 0] - dc[:, 1]) * 1e-4
        assert np.all(width > 0)
        boundary = adjacent[:, 1] - adjacent[:, 2]
        inside = adjacent[:, 3] - adjacent[:, 4]
        normals = np.array([[-1], [1]])
        charges = np.array([[-1, 1]])
        contact = 1000 * float(SI) * normals * charges * speeds * (c - eq)
        direction = 1 if sample["mirror"] else -1
        assert np.all(direction * contact * measured > 0)
        uncertainty_dc = (
            1000 * float(SI) * speeds * 0.5 * 10.0 ** (np.floor(np.log10(c)) - 8)
        )
        print(
            key,
            "max DC current deviations (+x, -x), density rounding contribution mA/cm^2",
            np.max(abs(contact - measured)),
            np.max(abs(contact + measured)),
            uncertainty_dc.max(),
        )
        minority = eq < eq[:, ::-1]
        assert np.count_nonzero(minority) == 2
        excess_flux = (speeds * (c - eq))[minority]
        for_half_cell = (
            np.column_stack([np.zeros(2), boundary, (3 * boundary + inside) / 4])
            * width[:, None]
            / 2
        )
        net_flux = excess_flux[:, None] - for_half_cell
        assert np.all(net_flux > 0)
        apparent.extend(abs(measured[minority, None]) * 1e-3 / net_flux)
        # Back out the majority population separately, with its unresolved
        # baseline kept distinct from the minority estimate of charge.
        signed_flux = direction * normals * charges * measured / (1000 * FOUR_DIGITS)
        implied = c - (signed_flux + for_half_cell[:, 2:3]) / speeds
        print(
            key, "majority population fractional offset", (implied / eq - 1)[~minority]
        )
    q = np.asarray(apparent)
    assert q.shape == (20, 3)
    print(
        "apparent charge C, direct, rectangular, linear", q.min(axis=0), q.max(axis=0)
    )
    print("maximum relative to SI", abs(q / float(SI) - 1).max(axis=0))
    print("maximum relative to four digits", abs(q / FOUR_DIGITS - 1).max(axis=0))
    assert np.ptp(q[:, 1]) / FOUR_DIGITS < 1e-5
    assert abs(q[:, 1] / FOUR_DIGITS - 1).max() < 1e-5
    assert abs(q[:, 2] / FOUR_DIGITS - 1).max() < 1e-8


def phasors(rows):
    return rows[:, ::2] + 1j * rows[:, 1::2]


def test_forward_ac_and_auxiliary_columns():
    for q in (float(SI), FOUR_DIGITS):
        diagnostic = []
        auxiliary = []
        separated = 0
        for key, sample, dc, ac, c0, speeds in fixtures():
            eq = np.asarray(c0, float)
            c = dc[:, 2:4]
            psi = phasors(ac[:, 10:12])
            np.testing.assert_array_equal(psi, [[0], [-1]])
            surface = phasors(ac[:, 12:16])
            measured = phasors(ac[:, 2:6])
            scale = 1000 * q * speeds * c
            physical = -np.array([[-1], [1]]) * scale * (psi + surface)
            residual = (measured - physical) / scale
            right = residual[1, 1]
            ratio = eq[1, 1] / c[1, 1]
            candidates = abs(np.array([right, right + ratio, right + 1]))
            print(
                key,
                q,
                "right hole, driven, fixed, omitted",
                candidates,
                "difference in Fermi last places",
                ratio * 1e6,
            )
            separated += ratio > 1e-6
            residual[1, 1] = right + ratio
            diagnostic.extend(abs(residual).ravel())
            printed = phasors(np.array(sample["density_columns"]))
            sign = np.array([1, -1])
            literal = sign * (psi + surface) * c
            positive = sign * psi * c + eq * surface
            negative = sign * psi * c + sign * eq * surface
            auxiliary.append(
                [
                    abs((printed - literal) / c).max(),
                    abs((printed / 25900 - positive) / np.maximum(eq, c)).max(),
                    abs((printed / 25900 - negative) / np.maximum(eq, c)).max(),
                ]
            )
        assert len(diagnostic) == 48 and separated == 7
        assert np.all(np.isfinite(diagnostic)) and np.all(np.isfinite(auxiliary))
        print(
            q,
            "fixed-reservoir forward maximum and misses above 1e-4, 1e-6",
            max(diagnostic),
            *[np.count_nonzero(np.array(diagnostic) > t) for t in (1e-4, 1e-6)],
        )
        print(
            "literal, positive, negative Fp auxiliary maxima", np.max(auxiliary, axis=0)
        )


def decimal_aggregates(profile, cf):
    """Multiply current by signed Z in decimal arithmetic to avoid dividing by tiny Y."""
    x = [D(str(v)) for v in profile[:, 1]]
    zr, zi = (D(str(v)) for v in cf[-1][3:5])
    widths = [b - a for a, b in pairwise(x)]
    assert min(widths) >= 0 and sum(widths) > 0
    components = []
    for column in (8, 9):
        j = [D(str(v)) for v in profile[:, column]]
        integral = sum(w * (a + b) / 2 for w, a, b in zip(widths, j, j[1:]))
        components.append(
            {
                "left": j[0],
                "right": j[-1],
                "terminal_mean": (j[0] + j[-1]) / 2,
                "node_mean": sum(j) / len(j),
                "node_median_components": median(j),
                "trapezoid_mean": integral / sum(widths),
            }
        )
    errors = {}
    mv = D("25.9")
    for key in components[0]:
        a, b = (v[key] for v in components)
        errors[key] = float(
            ((a * zr - b * zi - mv) ** 2 + (a * zi + b * zr) ** 2).sqrt() / mv
        )
    return errors


def profile_errors(batch):
    base = ARCHIVE.parent
    samples = json.loads((base / f"{batch}_native.json").read_text(encoding="utf8"))[
        "samples"
    ]
    errors = {}
    with localcontext() as ctx, np.load(base / f"{batch}_profiles.npz") as profiles:
        ctx.prec = 56
        assert set(profiles) == samples.keys()
        for name, sample in samples.items():
            profile = profiles[name]
            np.testing.assert_array_equal(
                profile[[0, -1]], np.asarray(sample["ac_endpoints"])[:, :10]
            )
            errors[name] = decimal_aggregates(profile, sample["cf"])
    return errors


def test_independent_aggregation():
    reported = json.loads(
        (ARCHIVE.parent / "spatial_results.json").read_text(encoding="utf8")
    )
    discrepancy = 0
    for batch, source, key in (
        ("light", "illuminated_results", "endpoint_Y_relative"),
        ("dark", "results", "endpoint_Y_error_relative"),
    ):
        previous = json.loads(
            (ARCHIVE.parent / f"{source}.json").read_text(encoding="utf8")
        )
        errors = profile_errors(batch)
        assert errors.keys() == reported[batch]["cases"].keys()
        for name, values in errors.items():
            reference = dict(reported[batch]["cases"][name]["error_relative"])
            reference["left"], reference["right"] = previous["cases"][name][key]
            assert reference.keys() == values.keys()
            discrepancy = max(
                discrepancy, max(abs(values[k] - reference[k]) for k in values)
            )
        for method in next(iter(errors.values())):
            results = np.array([row[method] for row in errors.values()])
            print(
                batch,
                method,
                "max and number of misses",
                results.max(),
                (results > 1e-6).sum(),
            )
            assert bool(np.all(results <= 1e-6)) == (method == "node_mean")
    print("maximum difference from signed archived ratios", discrepancy)
    assert discrepancy < 1e-12
