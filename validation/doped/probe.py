"""Optional local black-box capture. Only numerical exports enter the archive."""

import argparse
import json
import re
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ..acprobe.probe import compare
from ..compare import table
from ..diagnose_controls import FREQUENCY, native_batch
from ..native import cases


def jobs():
    for i, (name, p) in enumerate(cases()):
        for mirror in (False, True):
            label = f"z{i}m{int(mirror)}"
            yield name, (label, p, 300, mirror, -1 if mirror else 1)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def capture(base, name, job):
    label, p, temp, mirror, bias = job
    path = base / "results" / label
    files = {k: path.with_suffix("." + k) for k in ("eb", "ac", "cf")}
    for k, f in files.items():
        s = f.read_text("latin1")
        if k == "cf":
            s = s.split("Simulation of C-f curves")[-1]
        side = "left" if bias == -1 else "right"
        fields = {
            "Temperature": temp,
            "Frequency": FREQUENCY,
            "Workpoint bias voltage": 0,
        }
        if k != "cf":
            fields["actual bias voltage"] = 0
        if k == "ac":
            fields["actual frequency"] = FREQUENCY
        for key, want in fields.items():
            match = re.search(key + r"\s+(\S+)", s)
            if not match or float(match[1]) != want:
                raise ValueError(f"Wrong {key} in {f.name}")
        if not all(
            token in s
            for token in (
                label + ".def",
                f"voltage V applied to {side} contact",
                f"current positive when entering the {side} contact",
                label + ".gen" if p.spectrum else "Calculation in dark",
            )
        ):
            raise ValueError(f"Wrong input metadata in {f.name}")
        if k == "cf":
            cf = np.array(
                [list(map(float, l.split())) for l in s.strip().splitlines()[-5:]]
            )
            np.testing.assert_allclose(
                cf[:, 0], np.logspace(3, 5, 5), rtol=1e-8, atol=0
            )
    dc, ac = (table(files[k], "i\t") for k in ("eb", "ac"))
    if dc.shape[1] != 23 or ac.shape[1] != 24:
        raise ValueError("Unexpected profile format")
    np.testing.assert_array_equal(dc[:, :2], ac[:, :2])
    rows = dc[[0, -1]]
    edge = ac[[0, -1]]
    if not np.isfinite(np.concatenate([x.ravel() for x in (dc, ac, cf)])).all():
        raise ValueError("Nonfinite profile")
    return {
        "case": name,
        "mirror": mirror,
        "bias_setting": bias,
        "deck_sha256": digest(base / f"def/{label}.def"),
        "generation_sha256": digest(base / f"generation/{label}.gen")
        if p.spectrum
        else None,
        "export_sha256": {k: digest(f) for k, f in files.items()},
        "nodes": len(dc),
        "cf": cf[:, :5].tolist(),
        "ac_endpoints": edge[:, :16].tolist(),
        "density_columns": edge[:, 16:20].tolist(),
        "dc_adjacent": np.column_stack(
            (dc[[1, -2], 1], rows[:, 18:20], dc[[1, -2], 18:20])
        ).tolist(),
        "dc_endpoints": rows[:, [0, 1, 7, 8, 13, 14, 17, 18, 10]].tolist(),
    }


def archive(base, run, paths):
    samples = {job[0]: capture(base, name, job) for name, job in jobs()}
    with TemporaryDirectory(prefix="hl_pairs_") as tmp:
        pairs = [(k, k[:-1] + "1") for k in samples if k.endswith("0")]
        differences = dict(compare(Path(tmp), paths["rea"].resolve(), samples, pairs))
    return {
        "sha256": {k: digest(v) for k, v in paths.items()},
        "run": run,
        "frequency_Hz": FREQUENCY,
        "temperature_K": 300,
        "bias_V": 0,
        "cf_columns": ["Hz", "nF/cm2", "S/cm2", "Zre_ohm_cm2", "Zim_ohm_cm2"],
        "ac_endpoint_columns": [
            "index",
            "um",
            "Jn_re",
            "Jn_im",
            "Jp_re",
            "Jp_im",
            "Jd_re",
            "Jd_im",
            "J_re",
            "J_im",
            "psi_re",
            "psi_im",
            "Fn_re",
            "Fn_im",
            "Fp_re",
            "Fp_im",
        ],
        "density_columns": ["n_re", "n_im", "p_re", "p_im"],
        "dc_adjacent_columns": [
            "adjacent_um",
            "G_boundary_cm3_s",
            "R_boundary_cm3_s",
            "G_adjacent_cm3_s",
            "R_adjacent_cm3_s",
        ],
        "dc_endpoint_columns": [
            "index",
            "um",
            "n_cm3",
            "p_cm3",
            "Jn_mA_cm2",
            "Jp_mA_cm2",
            "J_mA_cm2",
            "G_cm3_s",
            "net_doping_cm3",
        ],
        "samples": samples,
        "rea": differences,
    }


def profiles(base, labels, path):
    with path.open("xb") as f:
        np.savez_compressed(
            f,
            **{k: table(base / "results" / (k + ".ac"), "i\t")[:, :10] for k in labels},
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("exe", "template", "rea", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    paths = {k: getattr(args, k) for k in ("exe", "template", "rea")}
    with TemporaryDirectory(prefix="hl_light_") as tmp:
        base = Path(tmp) / "native"
        run = native_batch(
            base,
            args.exe.resolve(),
            args.template,
            [job for _, job in jobs()],
            False,
            save_dc=True,
        )
        result = archive(base, run, paths)
        profiles(base, result["samples"], args.output.with_name("light_profiles.npz"))
    with args.output.open("x", encoding="utf8") as f:
        f.write(json.dumps(result, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
