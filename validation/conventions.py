"""Paired, same-data comparison and mesh refinement for each archived control."""

import json
import numpy as np

from .audit import HERE, CASES, Project, LIMITS, scaps, limits_for, check


def infer(name):
    folder = HERE / "data" / name
    project = Project.load(folder / "project.json")
    nc, nv = project.layers[0].nc, project.layers[0].nv
    if not all((x.nc, x.nv) == (nc, nv) for x in project.layers):
        raise ValueError(
            "This inversion assumes spatially constant densities of states"
        )
    with np.load(folder / "native.npz") as data:
        _, ec, fn, fp, ev, n, p = data["profile"][:, :7].T

    def voltage(delta, dos_ratio):
        log = np.log(dos_ratio)
        ok = abs(log) > 1
        return float(np.median(delta[ok] / log[ok]))

    return dict(electron_V=voltage(ec - fn, nc / n), hole_V=voltage(fp - ev, nv / p))


def paired(name):
    out = {"inferred": infer(name), "runs": []}
    for statistics, cells in (
        ("si", 40),
        ("legacy-25.9mV", 40),
        ("legacy-25.9mV", 80),
        ("legacy-25.9mV", 160),
    ):
        errors, details = scaps(name, statistics, cells)
        out["input_sha256"] = details["input_sha256"]
        out["runs"].append(
            dict(
                statistics=statistics,
                cells_per_layer=cells,
                errors=errors,
                gate_failures=check(errors, limits_for("scaps", name)),
                target_failures=check(errors, LIMITS["scaps_targets"]),
            )
        )
    return out


if __name__ == "__main__":
    result = {case: paired(case) for case in CASES}
    print(json.dumps(result, allow_nan=False, indent=2))
