"""Time serial calculations in a dedicated Python process.

Run from the repository root with python -m validation.performance. The
benchmark-only dependencies are psutil and threadpoolctl.
"""

import argparse
import gc
import hashlib
import json
import os
import platform
import sys
from dataclasses import replace
from pathlib import Path
from statistics import median
from time import perf_counter, process_time

HERE = Path(__file__).resolve().parent
SILICON = HERE / "data" / "silicon"
THREAD_SETTINGS = (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)
MESHES = (10, 20, 40, 80, 160)
TARGETS = {
    "consecutive_Jsc_A_cm2": 1e-5,
    "consecutive_J04_A_cm2": 1e-5,
    "consecutive_J078_relative": 5e-4,
    "peak_resident_MiB": 8 * 1024,
    "max_spread_A_cm2": 1e-5,
    "ion_inventory_drift": 1e-8,
}


def peak_resident(process):
    if sys.platform == "win32":
        return process.memory_info().peak_wset / 2**20
    import resource

    maximum = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return maximum / (2**20 if sys.platform == "darwin" else 1024)


def measure(label, function, repeats):
    """Exclude setup imports, preloading input, warm-up and repeat checks."""
    reference = function()
    elapsed, cpu = [], []
    for _ in range(repeats):
        gc.collect()
        started = perf_counter()
        cpu_start = process_time()
        value = function()
        cpu.append(process_time() - cpu_start)
        elapsed.append(perf_counter() - started)
        if value != reference:
            raise ArithmeticError(f"Nonrepeatable numerical summary for {label}")
    print(f"{label} median {median(elapsed):.3f} s", flush=True)
    return {
        "name": label,
        "median_wall_s": median(elapsed),
        "median_cpu_s": median(cpu),
        "wall_s": elapsed,
        "cpu_s": cpu,
        "result": reference,
    }


def mesh_test(project, reference, count):
    import numpy as np

    from helioloop_device import Device, metrics, sweep

    d = Device(replace(project, cells_per_layer=count))
    curve, states = sweep(d, reference[:, 0])
    power = metrics(curve, d.incident)
    current = curve[:, 1]
    error = current - reference[:, 1]
    generating = reference[:, 1] <= 0
    return {
        "cells_per_layer": count,
        "dof": 3 * d.count,
        "points": len(current),
        "Jsc_A_cm2": power["Jsc_A_cm2"],
        "J04_A_cm2": float(np.interp(0.4, curve[:, 0], current)),
        "J078_A_cm2": float(current[-1]),
        "max_spread_A_cm2": float(max(np.ptp(d.currents(s)) for s in states)),
        "native_Jsc_abs_error_A_cm2": float(abs(error[0])),
        "native_J078_abs_error_A_cm2": float(abs(error[-1])),
        "native_generating_max_abs_error_A_cm2": float(max(abs(error[generating]))),
        "native_rms_error_A_cm2": float(np.sqrt(np.mean(error**2))),
        "PCE_percent": power["PCE_percent"],
    }


def procedure(project, spec):
    from helioloop_device.experiment import experiment

    result = experiment(project, spec)
    tables, summary = result["tables"], result["summary"]
    kind = spec["kind"]
    short = {"table_count": len(tables)}
    if kind == "transient":
        data = tables["transient"]
        inventory = data["ion_1_cm2"]
        short.update(
            steps=summary["steps"],
            max_spread_A_cm2=max(data["current_spread_A_cm2"]),
            ion_inventory_drift=max(abs(x / inventory[0] - 1) for x in inventory),
            final_centroid_um=data["ion_1_centroid_um"][-1],
        )
    elif kind == "tandem":
        short.update(
            PCE_percent=summary["PCE_percent"],
            max_spread_A_cm2=summary["max_current_spread_A_cm2"],
            cell_points=[len(tables[f"cell_{i}"]["terminal_V"]) for i in (1, 2)],
        )
    elif kind == "scan":
        short.update(summary)
    elif kind == "eqe":
        short["peak_EQE"] = max(tables["response"]["EQE"])
    elif kind == "admittance":
        short["peak_C_F_cm2"] = max(tables["admittance"]["C_F_cm2"])
    else:
        raise ValueError(kind)
    return short


def run(repeats):
    for name in THREAD_SETTINGS:
        os.environ[name] = "1"
    import psutil
    import threadpoolctl

    proc = psutil.Process()
    affinity = None
    if hasattr(proc, "cpu_affinity"):
        eligible = proc.cpu_affinity()
        if len(eligible) > 2:
            proc.cpu_affinity(eligible[:2])
        affinity = proc.cpu_affinity()
    import numpy as np
    import scipy

    from helioloop_device import Project, silicon
    from helioloop_device.experiment import templates

    project = Project.load(SILICON / "project.json")
    with np.load(SILICON / "native.npz") as archive:
        reference = archive["iv"].copy()
    reference[:, 1] *= 1e-3
    np.testing.assert_allclose(reference[:, 0], np.arange(40) * 0.02, atol=1e-12)
    mesh, jobs = [], []
    specs = templates()
    standard = silicon()
    protocol = {
        "EQE": specs["Spectral response"],
        "admittance": specs["Admittance"],
        "network_32": specs["Monte Carlo"],
        "absorber_4": {
            "kind": "scan",
            "biases": specs["Parameter grid"]["biases"],
            "axes": {"1.width_um": [2.0, 3.0, 4.0, 5.0]},
        },
        "series": specs["Tandem · series"],
        "independent": specs["Tandem · independent"],
        "ions": specs["Ion scan · demo"],
    }
    failures = []
    with threadpoolctl.threadpool_limits(limits=1):
        for count in MESHES:
            trial = measure(
                f"silicon_{count}",
                lambda n=count: mesh_test(project, reference, n),
                repeats,
            )
            if mesh:
                prior, current = mesh[-1]["result"], trial["result"]
                delta = {
                    f"consecutive_{k}": abs(current[k] - prior[k])
                    for k in ("Jsc_A_cm2", "J04_A_cm2")
                }
                delta["consecutive_J078_relative"] = abs(
                    prior["J078_A_cm2"] / current["J078_A_cm2"] - 1
                )
                trial["change"] = delta
                trial["mesh_gate_pass"] = all(
                    value <= TARGETS[key] for key, value in delta.items()
                )
            mesh.append(trial)
        for name, spec in protocol.items():
            trial = measure(name, lambda s=spec: procedure(standard, s), repeats)
            trial["request"] = spec
            jobs.append(trial)
        threads = [
            {k: pool.get(k) for k in ("prefix", "version", "num_threads")}
            for pool in threadpoolctl.threadpool_info()
        ]
        if any(info["num_threads"] != 1 for info in threads):
            failures.append("library thread count")

    for item in mesh + jobs:
        for key in ("max_spread_A_cm2", "ion_inventory_drift"):
            if item["result"].get(key, 0.0) > TARGETS[key]:
                failures.append(f"{item['name']} {key}")
    if not mesh[-1]["mesh_gate_pass"]:
        failures.append("final mesh refinement")
    peak = peak_resident(proc)
    if peak > TARGETS["peak_resident_MiB"]:
        failures.append("peak resident memory")
    return {
        "environment": {
            "platform": platform.platform(),
            "architecture": platform.machine(),
            "processor": platform.processor(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "threadpoolctl": threadpoolctl.__version__,
            "psutil": psutil.__version__,
            "logical_cpus": os.cpu_count(),
            "affinity": affinity,
            "physical_memory_MiB": psutil.virtual_memory().total / 2**20,
            "numerical_threads": threads,
        },
        "repeats": repeats,
        "warmups_per_job": 1,
        "si_default_tolerance": project.tolerance,
        "input_sha256": {
            file: hashlib.sha256((SILICON / file).read_bytes()).hexdigest()
            for file in ("project.json", "native.npz")
        },
        "targets": TARGETS,
        "mesh": mesh,
        "protocols": jobs,
        "peak_resident_MiB": peak,
        "failures": failures,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--output", type=Path, default=Path("performance.local.json"))
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("Use at least one timed observation")
    report = run(args.repeats)
    args.output.write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    if report["failures"]:
        raise SystemExit(f"Failed criteria: {report['failures']}")


if __name__ == "__main__":
    main()
