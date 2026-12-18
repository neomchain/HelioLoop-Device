"""Hold out the laboratory operating-point table while extracting the metrics."""

from validation.sandia.check import compare


def test_sandia_flash_measurements():
    report = compare()
    assert [r["readings"] for r in report["samples"]] == [4099, 4021, 4032]
    for row in report["samples"]:
        assert not row["failures"], row
