"""Optional same-input comparison with a user-supplied HelioLoop checkout.

Run from the independent repository using
python -B -m validation.agent_compat PATH_TO_HELIOLOOP [--campaign]
"""

import argparse
import inspect
import json
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np

from helioloop_device import simulate

DATA = Path(__file__).resolve().parent / "data"

# Absolute regression limits, defined before comparing the two solvers.
LIMITS = {
    "terminal_voltage_V": 1e-6,
    "current_density_A_cm2": 1e-7,
    "incident_W_cm2": 1e-12,
    "max_current_spread_A_cm2": 1e-7,
}
METRIC_RTOL = 1e-5


def silicon_request():
    """Legacy JSON fixture with finite contact speeds, series and shunt losses."""
    project = json.loads((DATA / "silicon" / "project.json").read_bytes())
    project.update(series=0.45, shunt_conductance=2e-4)
    return {
        "project": project,
        "internal_voltages": np.linspace(-0.05, 0.55, 31).tolist(),
        "illumination_scale": 0.75,
        "light_ramp": [1e-8, 1e-4, 0.1, 0.5],
    }


def campaign_request(folder):
    project = json.loads((folder / "project.json").read_bytes())
    # The published deck applies the bias at the left contact.
    return {
        "project": project,
        "internal_voltages": (-np.linspace(-0.2, 1.2, 141)).tolist(),
        "illumination_scale": 1.0,
        "light_ramp": np.geomspace(1e-42, 1.0, 90).tolist(),
    }


def compare(actual, expected):
    if set(actual) != set(expected):
        raise AssertionError("Different response fields")
    errors = {}
    for key, limit in LIMITS.items():
        x = np.asarray(actual[key])
        y = np.asarray(expected[key])
        if x.shape != y.shape:
            raise AssertionError(f"Shape mismatch for {key}")
        np.testing.assert_allclose(x, y, atol=limit, rtol=0, equal_nan=False)
        errors[key] = float(np.max(abs(x - y)))
    for output in (actual, expected):
        if (
            not 0
            <= output["max_current_spread_A_cm2"]
            <= LIMITS["max_current_spread_A_cm2"]
        ):
            raise AssertionError("Current continuity limit exceeded")
    if "metrics" in expected:
        if set(actual["metrics"]) != set(expected["metrics"]):
            raise AssertionError("Different metric fields")
        errors["metrics"] = {}
        for key, value in expected["metrics"].items():
            x = actual["metrics"][key]
            np.testing.assert_allclose(
                x, value, rtol=METRIC_RTOL, atol=0, equal_nan=False
            )
            errors["metrics"][key] = abs(x - value)
    elif (
        actual["operating_points_unavailable"]
        != expected["operating_points_unavailable"]
    ):
        raise AssertionError("Changed operating point diagnostic")
    return errors


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("parent", type=Path, help="Path to a trusted HelioLoop checkout")
    ap.add_argument(
        "--campaign",
        action="store_true",
        help="Also compare the two archived Saygili sweeps",
    )
    args = ap.parse_args()
    parent = args.parent.resolve(strict=True)
    # Avoid touching __pycache__ or project data in the research system.
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(parent))
    from pvagent.device_simulator import simulate as legacy

    if (
        Path(inspect.getfile(legacy)).resolve()
        != parent / "pvagent/device_simulator/__init__.py"
    ):
        raise RuntimeError(
            "The imported adapter did not come from the specified checkout"
        )
    if inspect.signature(simulate) != inspect.signature(legacy):
        raise AssertionError("Incompatible simulate() signature")
    cases = [("silicon", silicon_request(), None)]
    if args.campaign:
        root = parent / "evidence/saygili-screening-20261214/calls"
        for name in ["0035-helioloop_device", "0053-helioloop_device"]:
            folder = root / name
            archived = json.loads((folder / "native.json").read_bytes())
            cases.append((name, campaign_request(folder), archived))

    reports = {}
    for name, request, archived in cases:
        wire = json.dumps(request, allow_nan=False, sort_keys=True).encode()
        reference = legacy(**json.loads(wire))
        actual = simulate(**json.loads(wire))
        json.dumps(actual, allow_nan=False)
        result = {
            "request_sha256": sha256(wire).hexdigest(),
            "points": len(request["internal_voltages"]),
            "max_absolute_differences": compare(actual, reference),
            "max_current_spread_A_cm2": actual["max_current_spread_A_cm2"],
        }
        if archived:
            result["archived_differences"] = compare(actual, archived)
        else:
            result["legacy_metrics"] = reference["metrics"]
        reports[name] = result
    print(json.dumps(reports, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
