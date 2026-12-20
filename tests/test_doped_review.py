"""Independent contact population and phasor checks. See docs/DopedReview.md."""

import json
from dataclasses import replace
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

import numpy as np
import pytest

from helioloop_device import Device, LinearResponse
from validation.acprobe.probe import jobs
from validation.doped.check import contact_density, invert, measure, tabulation_radius

Q = D("1.602176634e-19")
VT = D("0.0259")
ARCHIVE = Path(__file__).resolve().parents[1] / "validation" / "acprobe" / "native.json"
STUDY = ARCHIVE.parents[1] / "doped"


def populations(layer, metal):
    """Use mass action and the signed roots, keeping the small root in Decimal."""
    nc, nv = D(str(layer.nc)), D(str(layer.nv))
    gap, chi = D(str(layer.eg)), D(str(layer.chi))
    product = nc * nv * (-gap / VT).exp()
    if metal is None:
        fixed = D(str(layer.doping))
        total = (fixed**2 + 4 * product).sqrt()
        return (total + fixed) / 2, (total - fixed) / 2
    p = nv * ((D(str(metal)) - chi - gap) / VT).exp()
    return product / p, p


def reference(project, work):
    sides = project.layers[0], project.layers[-1]
    return [populations(layer, metal) for layer, metal in zip(sides, work)]


def current_slope(c, speed, normal, carrier, potential, surface, drive):
    """Two-sided derivative of the *nonlinear* outward particle exchange law."""
    sign = D(1 if carrier == 0 else -1)
    charge = -Q * sign
    v, f, e = (D(str(x)) for x in (potential, surface, drive))

    def current(eps):
        here = c * (eps * sign * (v + f)).exp()
        electrode = c * (eps * sign * (v + e)).exp()
        outward = D(str(speed)) * (here - electrode)
        return 1000 * normal * charge * outward

    step = D("1e-12")
    return float((current(step) - current(-step)) / (2 * step))


@pytest.mark.parametrize(
    "work", [(None, None), (4.38, None), (None, 4.72), (4.38, 4.72)]
)
def test_asymmetric_contact_exchange(work):
    original = next(p for name, p, _, _ in jobs() if name == "flat")
    a, b = original.layers
    project = replace(
        original,
        layers=(
            replace(a, doping=2e15, eg=1.01, chi=4.12),
            replace(b, doping=-6e17, eg=1.45, nc=3.2e18, nv=9e18),
        ),
        left_contact=(1900.0, 6.1e5),
        right_contact=(8.2e6, 740.0),
    )
    target = np.array([[0.6 - 0.7j, 0.2 + 0.3j], [0.25 + 0.1j, -0.8 + 0.11j]])
    rows = np.zeros((2, 16))
    rows[:, 1] = [0, a.width_um + b.width_um]
    rows[1, 10] = -1
    rows[:, 12:16] = [[0.2, -0.3, -0.1, 0.12], [0.93, 0.4, 0.07, -0.9]]
    rows[:, 6:8] = [[0.3, -2.4], [-0.9, 3.2]]
    with localcontext() as ctx:
        ctx.prec = 72
        density = reference(project, work)
        np.testing.assert_allclose(
            contact_density(project, work), np.array(density, float), atol=0, rtol=3e-12
        )
        for side, speeds in enumerate((project.left_contact, project.right_contact)):
            for carrier, speed in enumerate(speeds):
                z = target[side, carrier]
                for k, drive in enumerate((z.real, z.imag)):
                    j = 2 * carrier + k
                    rows[side, 2 + j] = current_slope(
                        density[side][carrier],
                        speed,
                        (-1, 1)[side],
                        carrier,
                        rows[side, 10 + k],
                        rows[side, 12 + j],
                        drive,
                    )
    rows[:, 8:10] = rows[:, 2:8].reshape(2, 3, 2).sum(axis=1)
    recovered = invert(project, work, rows)
    np.testing.assert_allclose(recovered, target, atol=1e-11, rtol=0)
    print(work, "synthetic maximum", abs(recovered - target).max())


def inferred_drive(rows, density, speeds):
    """Convert outward flux to the required reservoir population per quadrature."""
    external = np.empty((2, 2, 2))
    for side, normal in enumerate((-1, 1)):
        for carrier, charge in enumerate((-Q, Q)):
            for k in (0, 1):
                j = 2 * carrier + k
                potential = D(str(rows[side, 10 + k]))
                f = D(str(rows[side, 12 + j]))
                outward = normal * D(str(rows[side, 2 + j])) / (1000 * charge)
                active = density[side][carrier] * (-Q / charge)
                electrode = active * (potential + f) - outward / D(
                    str(speeds[side][carrier])
                )
                external[side, carrier, k] = float(electrode / active - potential)
    return external[:, :, 0] + 1j * external[:, :, 1]


def test_archived_population_and_inversion():
    archive = json.loads(ARCHIVE.read_text(encoding="utf8"))["samples"]
    seen = set()
    largest = np.zeros(2)
    for label, p, work, _ in jobs():
        seen.add(label)
        record = archive[label]
        np.testing.assert_equal(record["work_function_eV"], list(work))
        work = tuple(None if w is None else float(f"{w:.12f}") for w in work)
        rows = np.array(record["ac_endpoints"])
        with localcontext() as ctx:
            ctx.prec = 72
            c = reference(p, work)
            exact = inferred_drive(rows, c, (p.left_contact, p.right_contact))
        density = np.array(c, float)
        calc = contact_density(p, work)
        np.testing.assert_allclose(calc, density, atol=0, rtol=3e-12)
        surface = rows[:, 12:16:2] + 1j * rows[:, 13:16:2]
        scale = np.maximum(1.0, np.maximum(abs(surface), abs(exact - surface)))
        scaled = abs(invert(p, work, rows) - exact) / scale
        assert scaled.max() <= 5e-12
        largest = np.maximum(largest, [abs(calc / density - 1).max(), scaled.max()])
        # These observations are diagnostic. Passing arithmetic checks cannot
        # turn endpoint inconsistency into physical agreement.
        freq, _, _, re, im = record["cf"][-1]
        assert freq == 1e6
        currents = (rows[:, 8] + 1j * rows[:, 9]) * 1e-3
        mismatch = abs(currents * complex(re, im) / float(VT) - 1).max()
        fixed = abs(exact - [[0, 0], [1, 0]]).max()
        physical = abs(exact - [[0, 0], [1, 1]]).max()
        print(
            label,
            "drives",
            fixed,
            physical,
            "terminal",
            mismatch,
            "joint diagnostic",
            fixed <= 1e-4 and mismatch <= 1e-6,
        )
    assert seen == archive.keys()
    print("maximum density relative and scaled inverse error", largest)


def half_unit(x):
    """Half the last place for nonzero currents with seven significant digits."""
    assert x != 0
    return D("0.5").scaleb(x.adjusted() - 6)


def corner_bounds(p, work, rows):
    """Evaluate all choices of metal energy and current interval extrema."""
    radii = np.empty((2, 2))
    for i, (material, speed) in enumerate(
        ((p.layers[0], p.left_contact), (p.layers[-1], p.right_contact))
    ):
        phi = work[i]
        c = populations(material, phi)
        if phi is None:
            limits = [c]
        else:
            limits = [
                populations(material, D(str(phi)) + sign * D("5e-13"))
                for sign in (-1, 1)
            ]
        for j in (0, 1):
            extent = D(0)
            for k in (0, 1):
                current = D(str(rows[i, 2 + 2 * j + k]))
                values = [
                    (current + sign * half_unit(current)) / bound[j]
                    for sign in (-1, 1)
                    for bound in limits
                ]
                dev = max(abs(v - current / c[j]) for v in values)
                extent += (D("5e-7") + dev / (1000 * Q * D(str(speed[j])))) ** 2
            radii[i, j] = float(extent.sqrt())
    return radii


def test_rounded_intervals_and_diagnostic_support():
    records = json.loads(ARCHIVE.read_text(encoding="utf8"))["samples"]
    largest = np.zeros(2)
    for name, p, work, _ in jobs():
        r = records[name]
        work = tuple(None if w is None else float(f"{w:.12f}") for w in work)
        rows = np.asarray(r["ac_endpoints"])
        with localcontext() as ctx:
            ctx.prec = 72
            radius = corner_bounds(p, work, rows)
            exact = inferred_drive(
                rows, reference(p, work), (p.left_contact, p.right_contact)
            )
        reported = tabulation_radius(p, work, rows)
        np.testing.assert_allclose(reported, radius, atol=0, rtol=1e-11)
        y = 1 / complex(*r["cf"][-1][3:5])
        result = measure(p, work, rows, y)
        jt = (rows[:, 8] + 1j * rows[:, 9]) * 1e-3
        terminal_error = abs(jt - float(VT) * y).max() / abs(float(VT) * y)
        assert np.array_equal(rows[:, 10:12], [[0.0, 0.0], [-1.0, 0.0]])
        for key, right in (("physical", [1, 1]), ("fixed_right_hole", [1, 0])):
            upper = np.max(abs(exact - [[0, 0], right]) + radius)
            supported = result["hypotheses"][key]["supported_at_both_terminals"]
            assert supported == (upper <= 1e-4 and terminal_error <= 1e-6)
        fractions = []
        disjoint = []
        for k in (0, 1):
            totals = []
            for row in rows:
                comps = [D(str(x)) for x in row[2 + k : 10 : 2]]
                diff = abs(sum(comps[:3]) - comps[3])
                fractions.append(diff / sum(map(half_unit, comps)))
                totals.append(comps[3])
            disjoint.append(abs(totals[0] - totals[1]) / sum(map(half_unit, totals)))
        print(
            name,
            "sum interval fraction",
            float(max(fractions)),
            "total separation over widths",
            list(map(float, disjoint)),
        )
        largest = np.maximum(
            largest, [abs(reported / radius - 1).max(), float(max(fractions))]
        )
    print("maximum radius relative difference and current sum fraction", largest)


def test_archived_signed_frequency_metrics():
    native = json.loads(ARCHIVE.read_text(encoding="utf8"))["samples"]
    coarse = json.loads((STUDY / "frequency_results.json").read_text(encoding="utf8"))
    fine = json.loads((STUDY / "refinement_results.json").read_text(encoding="utf8"))
    assert coarse["cases"].keys() == native.keys()
    assert set(fine) == {"flat", "flatmirror", "barrier", "barriermirror"}
    largest = 0
    for cases, keys in (
        (coarse["cases"], ("relative", "absolute_S_cm2")),
        (fine, ("native_error_relative", "native_error_absolute_S_cm2")),
    ):
        for name, result in cases.items():
            sweep = native[name]["cf"]
            np.testing.assert_allclose(
                [row[0] for row in sweep], coarse["frequency_Hz"], atol=0, rtol=1e-8
            )
            for law in ("physical", "fixed_right_hole"):
                values = result[law]
                errors = []
                for datum, predicted in zip(
                    sweep, values["prediction_S_cm2"], strict=True
                ):
                    z = complex(*datum[3:5])
                    product = z * complex(*predicted)
                    residual = abs(1 - product)
                    errors.append((residual / abs(product), residual / abs(z)))
                maxima = np.max(errors, axis=0)
                published = np.array([values[k] for k in keys])
                np.testing.assert_allclose(published, maxima, rtol=5e-10, atol=0)
                largest = max(largest, abs(published / maxima - 1).max())
    print("maximum relative error in reported sweep metrics", largest)


def test_physical_operator_at_spatial_frequency():
    report = json.loads((STUDY / "frequency_results.json").read_text(encoding="utf8"))
    assert report["frequency_Hz"][-1] == 1e6
    worst_ratio = 0
    for name, project, work, _ in jobs():
        a, b = (None if w is None else float(f"{w:.12f}") for w in work)
        device = Device(
            replace(
                project,
                cells_per_layer=160,
                left_work_function=a,
                right_work_function=b,
            )
        )
        prediction = report["cases"][name]["physical"]["prediction_S_cm2"]
        target = complex(*prediction[-1])
        y = LinearResponse(device, device.equilibrium()).admittance(1e6)
        ratio = abs(y - target) / (1e-8 + 2e-6 * abs(target))
        assert ratio <= 1, (name, ratio)
        worst_ratio = max(worst_ratio, ratio)
    print("maximum production to physical flux error over limit", worst_ratio)
