"""Factorial experiment on native output conventions. Optional external probe."""

import argparse
import json
from dataclasses import replace
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from ..acprobe.probe import compare
from ..diagnose_controls import native_batch
from ..native import cases
from .probe import capture, digest, profiles


def experiments():
    silicon = next(cases())[1]
    for fixed, mirror, reverse, dim in product(range(2), repeat=4):
        label = f"m{fixed}{mirror}{reverse}{dim}"
        p = replace(silicon, spectrum=((650.0, 4e16),)) if dim else silicon
        yield (label, p, 300, bool(mirror), -1 if reverse else 1)


def run(base, exe, template):
    jobs = list(experiments())
    fixed = [label for label, *_ in jobs if label[1] == "1"]
    return native_batch(
        base, exe, template, jobs, False, save_dc=True, fixed_mesh=fixed
    )


def export(base, run_info, paths, output):
    samples = {job[0]: capture(base, "silicon", job) for job in experiments()}
    for label, s in samples.items():
        s["fixed_mesh"] = label[1] == "1"
        s["flux_fraction"] = 0.125 if label[-1] == "1" else 1.0
    with TemporaryDirectory(prefix="hl_factor_") as tmp:
        pairs = [
            ("m0000", "m1000"),
            ("m0000", "m0010"),
            ("m0000", "m0100"),
            ("m0000", "m0001"),
        ]
        diff = dict(compare(Path(tmp), paths["rea"].resolve(), samples, pairs))
    result = {
        "sha256": {k: digest(v) for k, v in paths.items()},
        "run": run_info,
        "frequency_Hz": 100000,
        "samples": samples,
        "rea": diff,
    }
    profiles(base, samples, output.with_name("mesh_profiles.npz"))
    with output.open("x", encoding="utf8") as stream:
        stream.write(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("exe", "template", "rea", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    paths = {k: getattr(args, k).resolve() for k in ("exe", "template", "rea")}
    with TemporaryDirectory(prefix="hl_factor_") as tmp:
        base = Path(tmp) / "native"
        run_info = run(base, paths["exe"], paths["template"])
        export(base, run_info, paths, args.output)
