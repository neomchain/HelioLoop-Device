"""Reference-only bounds for the mismatched 4T archive."""

import json
from decimal import Decimal as D

import pytest

from validation.pairing.archive import Ranges
from validation.pairing.check import HERE, REF, enclose, report, separation


def test_closed_intervals():
    # Linear current J=1-V/2. The true maximum 0.5 lies between the knots.
    r = enclose([(D(-1), D("1.5")), (D(0), D(1)), (D(".1"), D(".95")), (D(2), D(0))])
    assert r["Pmp_mW_cm2"] == (D(".095"), D("1.9"))
    assert separation(r["Pmp_mW_cm2"], D(".5")) == 0
    assert separation(r["Pmp_mW_cm2"], D("2.1")) == D(".2")
    with pytest.raises(ValueError):
        enclose([(0, 1), (1, -1)])
    with pytest.raises(ValueError):
        enclose([(-1, 1), (1, -1), (1, 0)])
    with pytest.raises(ValueError):
        Ranges(b"", b"")


def test_trace_compatibility():
    r = report()
    assert json.loads(json.dumps(r, default=str)) == json.loads(
        (HERE / "results.json").read_text(encoding="utf-8")
    )
    original = json.loads(
        (REF / "results.json").read_text(encoding="utf-8"), parse_float=D
    )["cases"]["four_terminal"]
    assert r["stc_sum_percent"] == original["reference_sum_PCE_percent"]
    assert r["ordered_distinct_pairs"] == 56
    assert r["voc_and_common_scale_Jsc_candidates"] == 0
    assert r["common_scale_excluded"]
    assert r["scale_intervals_for_Jsc"][0][1] < r["scale_intervals_for_Jsc"][1][0]
    assert set(r["primary_misses"]) == set(original["failed"])
    for k, m in r["pair_diagnostics"].items():
        assert m["limit"] == original["limits"][k]
        assert r["primary"]["min_error"][k] <= original["errors"][k]
        if k in original["failed"]:
            assert m["possible_pairs"] == 0
            assert m["minimum_over_pairs"] > m["limit"]
    assert 0 < r["bottom_Voc_min_gap_V"] < original["limits"]["max_Voc_V"]
    # Independent optimization from the frozen measurement replay must lie
    # inside both the individual and combined sample envelopes.
    for trace, extracted in zip(("aperture", "5BL"), original["from_IV"]):
        lower, upper = r["traces"][trace]["Pmp_mW_cm2"]
        # Compare the archived binary64 values in their original precision.
        assert float(lower) <= float(extracted["PCE_pp"]) <= float(upper)
    low, high = r["primary"]["Pmp_mW_cm2"]
    assert low <= original["assembled_PCE_percent"] <= high
    assert high + original["limits"]["PCE_pp"] < original["reference_sum_PCE_percent"]
    stress = r["illustrative_primary_stress"]
    assert stress["power_ceiling_mW_cm2"] > high
    assert stress["min_PCE_error_pp"] > original["limits"]["PCE_pp"]


def test_workbook_observations():
    # Live replay of the pinned workbook is optional. These are descriptive
    # observations only, checked against the CSV sizes already in the repo.
    import csv

    record = json.loads((HERE / "workbook.json").read_text(encoding="utf-8"))
    for name, sheet in record["sheets"].items():
        with (REF / "nlr" / f"MR281_igor_{name}.csv").open(encoding="utf-8") as f:
            numeric = 0
            for row in csv.reader(f):
                for x in row:
                    try:
                        float(x)
                    except ValueError:
                        continue
                    numeric += 1
            assert sheet["matching_binary64_numbers"] == numeric
    assert record["sheets"]["STC"]["formula_count"] == 0
    assert record["sheets"]["IV"]["formula_columns"] == list("ACEGIKMO")
