"""Generate independent endpoint checks for both thermal conventions."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from helioloop_device import Project

from .collocation import solve

HERE = Path(__file__).resolve().parent
PLAN = json.loads((HERE / "plan.json").read_text(encoding="utf8"))
REPEAT = json.loads((HERE / "repeat.json").read_text(encoding="utf8"))


def contrast(a, b):
    return {
        "short_A_cm2": abs(a[0] - b[0]),
        "end_relative": abs((a[-1] - b[-1]) / b[-1]),
    }


def repeat(q, r):
    errors = contrast([x["current_A_cm2"] for x in q], [x["current_A_cm2"] for x in r])
    errors["pass"] = all(v <= PLAN["repeat_" + k] for k, v in errors.items())
    return errors


def reference(project, peak_voltage):
    runs = []
    tolerances = list(PLAN["collocation_residual"])
    for tol in (*tolerances, REPEAT["residual"]):
        data = solve(
            project,
            peak_voltage,
            tol,
            PLAN["collocation_voltage_step_V"],
            PLAN["max_nodes"],
        )
        record = {
            "requested": tol,
            "points": data,
            "spread_pass": all(
                v["spread_A_cm2"] <= PLAN["max_current_spread_A_cm2"] for v in data
            ),
        }
        if runs:
            result = repeat(runs[-1]["points"], data)
            record["repeat"] = result
        runs.append(record)
        if len(runs) == 2 and record["repeat"]["pass"]:
            break
    return runs


def generate():
    results = {}
    for name in PLAN["cases"]:
        folder = HERE.parent / "data" / name
        project = Project.load(folder / "project.json")
        with np.load(folder / "native.npz") as native:
            maximum = native["iv"][-1, 0]
        results[name] = {}
        for convention in PLAN["conventions"]:
            p = replace(project, statistics_convention=convention)
            results[name][convention] = reference(p, maximum)
    return results


if __name__ == "__main__":
    report = generate()
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(
        int(
            any(
                not run["spread_pass"] or not run.get("repeat", {}).get("pass", True)
                for case in report.values()
                for runs in case.values()
                for run in runs
            )
        )
    )
