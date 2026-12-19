import json
import numpy as np
import pytest

from helioloop_device import PortMap, silicon
from helioloop_device.experiment import templates, experiment, export_experiment
from validation.coupled.evaluate import run, lab


def test_measured_map_decision():
    result = run()
    assert not result["primary"][lab.WB]["failures"]
    assert result["primary"][lab.MS]["failures"] == ["generating_coverage_min"]
    assert not result["passed"]
    assert "voltage_rmse_V" in result["sensitivity"][lab.WB + "_main_2"]["failures"]
    assert "PCE_pp" in result["sensitivity"][lab.MS + "_main_2"]["failures"]


def test_voltage_axes_and_singular_endpoint():
    a, b = np.meshgrid([0.0, 1.0], [0.0, 1.0], indexing="ij")
    singular = PortMap([0.0, 1.0], [0.0, 1.0], a + b, a + b)
    r = singular.invert([[0, 0], [2, 2], [1, 1], [0, 1]])
    np.testing.assert_array_equal(r.covered, [True, True, False, False])
    np.testing.assert_array_equal(r.ambiguous, [False, False, True, False])
    np.testing.assert_array_equal(r.voltage[:2], [[0.0, 0.0], [1.0, 1.0]])
    j = a + 0.5 * a * b
    forward = PortMap([0.0, 1.0], [0.0, 1.0], j, b)
    reverse = PortMap([1.0, 0.0], [0.0, 1.0], j[::-1], b[::-1])
    query = [[0.4, 0.1], [0.45, 0.85]]
    np.testing.assert_allclose(
        reverse.invert(query).voltage, forward.invert(query).voltage
    )
    with pytest.raises(ValueError):
        PortMap([0.0, 1.0], [0.0, 1.0], np.full_like(a, np.nan), b)


def test_protocol_safely_reports_uncovered_queries(tmp_path):
    p = silicon()
    request = templates()["Measured tandem map"]
    request["current"].append([10.0, 20.0])
    out = experiment(p, request)
    assert out["summary"]["covered"] == 3
    assert out["tables"]["predictions"]["VA_V"][-1] is None
    json.dumps(out, allow_nan=False)
    export_experiment(tmp_path / "measurement", p, request, out)
    assert (tmp_path / "measurement" / "predictions.csv").is_file()
