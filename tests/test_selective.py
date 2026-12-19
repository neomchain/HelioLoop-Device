"""Recompute the dark selective contact measurements, retaining the native failures."""

import json
import numpy as np

from validation.selective.check import HERE, LIMITS, evaluate, jobs, reservoir_response
from validation.selective.probe import PAIRS


def test_archived_contact_experiment():
    native = json.loads((HERE / "native.json").read_text(encoding="utf-8"))
    original = json.loads(
        (HERE.parent / "acprobe" / "native.json").read_text(encoding="utf-8")
    )
    assert native["sha256"] == original["sha256"]
    raw = native["samples"]
    assert (
        set(raw) == set(native["run"]["deck_sha256"]) == {name for name, *_ in jobs()}
    )
    for a, b in PAIRS:
        assert raw[a]["cf"] != raw[b]["cf"]
        assert native["rea"][f"{a}_vs_{b}"]["status"] == "changed"
    for name, p, _, _ in jobs():
        # This is a retrospective guard on the inferred quantities. The prospective
        # comparison below uses the originally specified impedance criteria.
        excitation = reservoir_response(p, raw[name])
        np.testing.assert_allclose(excitation, [[0, 0], [1, 0]], atol=1e-4, rtol=0)
        assert abs(excitation[1, 1] - 1) > 0.999
        endpoints = np.asarray(raw[name]["ac_endpoints"])
        y = (endpoints[:, 8] + 1j * endpoints[:, 9]) * 1e-3 / 0.0259
        _, _, _, re, im = raw[name]["cf"][-1]
        np.testing.assert_allclose(y, 1 / (re + 1j * im), rtol=1e-6, atol=0)


def test_native_selective_replay():
    live = evaluate()
    saved = json.loads((HERE / "results.json").read_text(encoding="utf-8"))
    assert set(live) == set(saved) and len(live) == 12
    passed = {
        "helioloop_complex_relative_160",
        "intrinsic_omitted_drive_counterfactual_relative",
    }
    for label, r in live.items():
        result = saved[label]
        assert (
            set(r["checks"])
            == set(result["checks"])
            == set(LIMITS) - {"scope", "flux_complex_relative_160"}
        )
        for table in (r, result):
            for key, record in table["checks"].items():
                assert 0 <= record["error"] and record["limit"] == LIMITS[key]
                assert (
                    record["passed"]
                    == (record["error"] <= LIMITS[key])
                    == (key in passed)
                )
            assert table["mesh_errors"]["160"] < table["mesh_errors"]["40"]
        for field in (
            "native_G_over_secant",
            "native_secants_S_cm2",
            "dc_S_cm2",
            "diagnostic_dc_S_cm2",
        ):
            np.testing.assert_allclose(r[field], result[field], rtol=1e-10, atol=0)
        np.testing.assert_allclose(
            r["inferred_drive_at_1MHz"]["real"],
            result["inferred_drive_at_1MHz"]["real"],
            atol=1e-12,
            rtol=0,
        )
