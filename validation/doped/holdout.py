"""Acquire a second spatial series with the original dark experiment."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from ..acprobe.probe import external, parse
from .probe import digest, profiles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("exe", "template", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="hl_dark_") as tmp:
        base = Path(tmp) / "native"
        run = external(base, args.exe.resolve(), args.template)
        samples = dict(parse(base))
        output = {
            "sha256": {"exe": digest(args.exe), "template": digest(args.template)},
            "frequency_Hz": 1000000,
            "run": run,
            "samples": samples,
        }
        profiles(base, samples, args.output.with_name("dark_profiles.npz"))
        with args.output.open("x", encoding="utf8") as f:
            f.write(json.dumps(output, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
