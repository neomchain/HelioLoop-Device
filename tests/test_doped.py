"""Replay diagnostics while keeping scientific rejection separate from regression."""

import json

import numpy as np
import pytest

from validation.doped import check, frequency, illuminated, refinement, spatial


def archived(name):
    return json.loads((check.HERE / name).read_text(encoding="utf8"))


def test_distinguish_contact_inversion_from_current_continuity():
    result = check.evaluate()
    assert result["supported"] == archived("results.json")["supported"]
    assert not result["supported"]["physical"]
    assert len(result["supported"]["fixed_right_hole"]) == 11
    assert len(result["mirrors"]) == 5
    for name, r in result["cases"].items():
        assert r["hypotheses"]["physical"]["classification"] == "incompatible"
        assert r["hypotheses"]["fixed_right_hole"]["classification"] == "compatible"
        assert r["terminal_consistency"] == (name not in result["mirrors"])
        if name in result["mirrors"]:
            assert r["imbalance_lower_bound_S_cm2"] > 0
            assert not result["mirrors"][name]["passed"]


def test_frequency_laws_and_refinement():
    assert frequency.maximum_relative(np.ones(2), np.array([1.0, 0.0])) is None
    coarse = frequency.evaluate()
    fine = refinement.evaluate()
    assert not coarse["physical_acceptance"]
    assert all(t["passed"] for t in coarse["mirrors"].values())
    assert len(coarse["cases"]) == 16
    assert (
        sum(c["fixed_right_hole"]["supported"] for c in coarse["cases"].values()) == 6
    )
    assert sum(c["physical"]["tests"]["mesh"] for c in coarse["cases"].values()) == 6
    for live, ref in [
        (coarse["cases"], archived("frequency_results.json")["cases"]),
        (fine, archived("refinement_results.json")),
    ]:
        assert set(live) == set(ref)
        for key, c in live.items():
            for mode in frequency.MODES:
                a, b = c[mode], ref[key][mode]
                np.testing.assert_allclose(
                    a["prediction_S_cm2"], b["prediction_S_cm2"], rtol=1e-6, atol=1e-10
                )
                if live is fine:
                    for k in ("mesh_pass", "native_pass", "face_pass", "second_order"):
                        assert a[k] == b[k]
                    assert a["second_order"] and a["face_pass"]
                else:
                    assert a["tests"] == b["tests"]
                    assert not c["physical"]["supported"]
    for key, c in fine.items():
        assert c["physical"]["mesh_pass"] and not c["physical"]["native_pass"]
        assert c["fixed_right_hole"]["mesh_pass"] == key.endswith("mirror")


def test_actual_operating_points_and_distinguishability():
    result = illuminated.evaluate()
    recorded = archived("illuminated_results.json")
    assert result["archive_sha256_LF"] == recorded["archive_sha256_LF"]
    assert not result["physical_acceptance"]
    assert len(result["mirrors"]) == 6 and not any(
        r["passed"] for r in result["mirrors"].values()
    )
    native = archived("light_native.json")
    assert len(native["rea"]) == 6
    assert all(r["status"] == "changed" for r in native["rea"].values())
    assert len(result["cases"]) == 12
    for label, r in result["cases"].items():
        sample = native["samples"][label]
        assert r["replicated"] and r["terminal_consistency"] == sample["mirror"]
        assert r["psi_error"] == 0
        for mode, h in r["hypotheses"].items():
            assert (
                h["channels"]
                == recorded["cases"][label]["hypotheses"][mode]["channels"]
            )
            assert h["supported"] == (mode == "fixed_right_hole" and label == "z2m1")
        if not sample["mirror"]:
            assert r["hypotheses"]["physical"]["channels"][1][1] == "incompatible"
            assert r["hypotheses"]["fixed_right_hole"]["channels"][1][1] == "compatible"
        elif sample["case"] != "silicon-dark":
            assert r["hypotheses"]["physical"]["channels"][1][1] == "unresolved"


def test_bad_contact_input_and_undetermined_resolution():
    unit = np.ones((2, 2))
    rows = np.zeros((2, 16))
    for bad in [np.zeros_like(unit), np.ones(2), unit * np.inf]:
        with pytest.raises(ValueError):
            illuminated.infer(unit, bad, unit, rows)
    radius, complete = illuminated.uncertainty(unit, unit, unit, rows)
    assert not complete.any()
    assert illuminated.classify(unit, radius, complete)["overall"] == "unresolved"


def test_node_average_is_not_a_conservation_test():
    report = spatial.evaluate()
    assert report["dark"]["prediction_matched"]
    assert report["dark"]["repeat_max_absolute"] == {"cf": 0, "ac_endpoints": 0}
    for name, expected, misses in (("light", 3294, 6), ("dark", 2600, 5)):
        assert report[name]["common"] == ["node_mean"]
        records = report[name]["cases"]
        assert sum(t["nodes"] for t in records.values()) == expected
        assert (
            sum(t["all_points_max_relative"] > 1e-6 for t in records.values()) == misses
        )
        assert (
            sum(t["total_spread_lower_relative"] > 2e-6 for t in records.values())
            == misses
        )
        assert not any(t["rows_outside_sum_bound"] for t in records.values())
