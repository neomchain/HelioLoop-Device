"""Offline replay of the archived dark probes, including the native misses."""

import json

import numpy as np
import pytest
from scipy.constants import elementary_charge as q, epsilon_0
from scipy.linalg import expm

from validation.acprobe import slab


NATIVE = json.loads((slab.HERE / "native.json").read_text(encoding="utf8"))
SAMPLES = NATIVE["samples"]
SAVED = json.loads((slab.HERE / "measurements.json").read_text(encoding="utf8"))
SPEEDS = {"fast": 1e7, "medium": 1e5, "slow": 1e4, "reversebias": 1e7}


def propagate(speed, frequency):
    """Solve the charge-density boundary value problem without slab.theory."""
    length, mu, vt = 1e-4, 100.0, 0.0259
    ni = 1e18 * np.exp(-0.4 / vt)
    r = speed * length / (mu * vt)
    b = q * ni * length**2 / (11.7 * epsilon_0 / 100 * vt)
    s = 2j * np.pi * frequency * length**2 / (mu * vt)
    # Fields in order: dln(n)-dln(p), potential gradient, conduction
    # current, potential. The independent coordinate spans [0, 1].
    end = expm([[0, 2, 1, 0], [b, 0, 0, 0], [s, 0, 0, 0], [0, 1, 0, 0]])
    # Left and right exchange laws, then unit thermal voltage across film.
    system = np.array([[-r, 0, 1, 0], r * end[0] + end[2], [0, 0, 0, 1], end[3]])
    # Column two adds a right hole drive mismatch of one thermal voltage.
    _, gradient, current, _ = np.linalg.solve(system, [[0, 0], [0, r], [0, 0], [1, 1]])
    return q * mu * ni / length * (s * gradient / b - current)


def measured(label):
    raw = SAMPLES[label]
    v, j = np.asarray(raw["iv"]).T
    np.testing.assert_allclose(v, np.arange(-2, 3) * 1e-4, atol=1e-10, rtol=0)
    slopes = 1e-3 * (j[3:] - j[1::-1]) / (v[3:] - v[1::-1])
    _, _, _, re, im = np.asarray(raw["cf"]).T
    return slopes, 1 / (re + 1j * im)


def assert_record(check, error, criterion):
    assert check["limit"] == slab.LIMITS[criterion]
    assert check["passed"] == (error <= slab.LIMITS[criterion])
    # Precision of a recomputed statistic, separate from acceptance limits.
    assert check["error"] == pytest.approx(error, abs=2e-12, rel=1e-8)


@pytest.mark.parametrize("label", SPEEDS)
def test_independent_intrinsic_slab(label):
    project = next(p for name, p, _, _ in slab.jobs() if name == label)
    entry = SAVED[label]
    dc, y = measured(label)
    f = np.r_[0.0, slab.GRID]
    full, split = np.array([propagate(SPEEDS[label], freq) for freq in f]).T
    for ref, omitted, key in ((full, False, "physical_f_G_C"), (split, True, "diagnostic_f_G_C")):
        np.testing.assert_allclose(slab.theory(project, f, omit=omitted), ref, rtol=1e-12)
        freq, g, c = np.asarray(entry[key]).T
        np.testing.assert_allclose(freq, f[1:], rtol=1e-12)
        # scipy.constants uses different CODATA permittivities across releases.
        np.testing.assert_allclose(g + 2j * np.pi * freq * c * 1e-9, ref[1:], rtol=1e-8)
    np.testing.assert_allclose(split[0], full[0] / 2, rtol=1e-12)
    np.testing.assert_allclose(entry["physical_dc_S_cm2"], full[0], rtol=1e-12)
    np.testing.assert_allclose(entry["native_secants_S_cm2"], dc, rtol=1e-12)
    ratio = y[0].real / dc[0]
    np.testing.assert_allclose(entry["native_low_f_G_over_secant"], ratio, rtol=1e-12)
    checks = entry["checks"]
    assert_record(checks["native_dc"], max(abs(dc / full[0] - 1)), "intrinsic_dc_relative")
    assert_record(checks["native_ac"], max(abs(y / full[1:] - 1)), "intrinsic_complex_relative")
    assert_record(checks["native_low_f_vs_dc"], abs(ratio - 1), "intrinsic_dc_to_low_frequency_relative")
    assert_record(checks["counterfactual"], max(abs(y / split[1:] - 1)),
                  "intrinsic_omitted_drive_counterfactual_relative")


def test_slab_replay_and_exchange():
    live = slab.evaluate()
    assert set(live) == set(SAVED) == set(SPEEDS) | {"exchange"}
    expected = {"physical_solver": True, "mesh": True, "native_dc": False,
                "native_ac": False, "native_low_f_vs_dc": False, "counterfactual": True}
    for report in (live, SAVED):
        for label in SPEEDS:
            row = report[label]
            checks = row["checks"]
            assert {k: v["passed"] for k, v in checks.items()} == expected
            errors = row["mesh_errors_at_20_40_80_160"]
            assert len(errors) == 4 and np.isfinite(errors).all()
            assert_record(checks["physical_solver"], errors[-1], "intrinsic_complex_relative")
            assert_record(checks["mesh"], checks["mesh"]["error"], "helioloop_mesh_80_vs_160_relative")
        exchange = report["exchange"]
        assert {k: v["passed"] for k, v in exchange.items()} == {
            "native_dc": True, "native_ac": False, "physical_solver": True
        }
        for kind, p, n in zip(("native_dc", "native_ac"), measured("pfilm"), measured("nfilm")):
            assert_record(exchange[kind], max(abs(p / n - 1)), "carrier_exchange_symmetry_relative")
        assert exchange["physical_solver"]["error"] <= slab.LIMITS["carrier_exchange_symmetry_relative"]


def test_probe_integrity_and_rea_comparisons():
    assert len(SAMPLES) == 16
    assert set(SAMPLES) == set(NATIVE["run"]["deck_sha256"])
    negatives = 0
    for label, project, work, bias in slab.jobs():
        raw = SAMPLES[label]
        assert raw["bias_setting"] == bias
        assert raw["work_function_eV"] == list(work)
        f, c, g, re, im = np.asarray(raw["cf"]).T
        np.testing.assert_allclose(f, slab.GRID, rtol=1e-8)
        y = 1 / (re + 1j * im)
        negatives += np.count_nonzero(y.real < 0)
        # Printed column consistency only. Preserve negative signed values.
        np.testing.assert_allclose(c, y.imag * 1e9 / (2 * np.pi * f), rtol=2e-8)
        np.testing.assert_allclose(g, np.where(y.real < 0, 1e-12, y.real), rtol=2e-8)
        endpoints = np.asarray(raw["ac_endpoints"])
        assert endpoints.shape == (2, 16) and np.isfinite(endpoints).all()
        if len(project.layers) == 1:
            terminal = (endpoints[:, 8] + 1j * endpoints[:, 9]) / 25.9
            np.testing.assert_allclose(terminal, y[-1], rtol=1e-6)
    assert negatives == 30
    assert set(NATIVE["rea"]) == {"fast_vs_reversebias", "pfilm_vs_nfilm",
                                  "flat_vs_bothfixed", "flat_vs_flatmirror"}
    for pair, result in NATIVE["rea"].items():
        left, right = pair.split("_vs_")
        equal = SAMPLES[left]["cf"] == SAMPLES[right]["cf"]
        assert equal == (pair == "fast_vs_reversebias")
        assert result["status"] == ("unchanged" if equal else "changed")
        assert result["summary"]["contradiction"] == result["summary"]["unknown"] == 0
