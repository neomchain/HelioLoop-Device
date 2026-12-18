"""Check fresh SCAPS silicon exports against the archived numerical tables."""

import argparse
import json
from pathlib import Path

import numpy as np

from .audit import HERE, LIMITS, digest
from .compare import table


def replay(folder, reflected):
    archive = HERE / "data" / "silicon"
    kind = "reflected" if reflected else "native"
    provenance = json.loads((folder / "provenance.json").read_text())
    reference = json.loads(
        (archive / ("reflected_" * reflected + "provenance.json")).read_text()
    )
    if any(provenance[k] != reference[k] for k in ("deck_sha256", "scripts")):
        raise ValueError("Deck or scripts differ from the original experiment")
    columns = {
        "cv": ("cv", "v(V)", [0, 1, 2]),
        "cf": ("cf", "f(Hz)", [0, 1, 2]),
    }
    if reflected:
        columns["qe"] = ("qe", "lambda(nm)", [0, 1])
    else:
        columns["iv"] = ("iv", "v(V)", [0, 1])
        columns["profile"] = ("eb", "i\t", [1, 3, 4, 5, 6, 7, 8, 12, 13, 14, 18, 19])
    out = {
        "deck_sha256": provenance["deck_sha256"],
        "exit_code": provenance["exit"],
        "tables": {},
    }
    bound = LIMITS["fresh_native"]["max_relative_with_1e-7_floor"]
    with np.load(archive / f"{kind}.npz") as raw:
        for key, (ext, header, cols) in columns.items():
            path = folder / f"case.{ext}"
            actual, ref = table(path, header)[:, cols], raw[key]
            if actual.shape != ref.shape:
                raise ValueError(f"Shape mismatch for {key}")
            delta = abs(actual - ref)
            error = np.max(delta / np.maximum(abs(ref), 1e-7))
            out["tables"][key] = {
                "shape": ref.shape,
                "export_sha256": digest(path),
                "max_relative_with_1e_7_floor": float(error),
                "passed": bool(error <= bound),
            }
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("reflected", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = {
        "criterion": LIMITS["fresh_native"],
        "native": replay(args.native / "silicon", False),
        "reflected": replay(args.reflected / "silicon", True),
    }
    args.output.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    raise SystemExit(
        int(
            any(
                not value["passed"]
                for key in ("native", "reflected")
                for value in result[key]["tables"].values()
            )
        )
    )
