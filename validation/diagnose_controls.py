"""Optional local SCAPS probes and an offline AC sensitivity study.

This script is external to the engine and to the scientific acceptance tests.
See docs/Controls.md for units, interpretation, and native reproduction.
"""

import argparse
import json
import re
import shutil
import subprocess
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from helioloop_device import Device, LinearResponse, Project
from helioloop_device.engine import Q

from .compare import table
from .native import cases, deck, set_field

DATA = Path(__file__).parent / "data"
CONVENTION = "legacy-25.9mV"
FREQUENCY = 100_000


def sensitivity():
    """Nonphysical counterfactual. Leave DC, mesh and Jacobian unchanged."""
    for label, _ in cases():
        folder = DATA / label
        project = replace(
            Project.load(folder / "project.json"), statistics_convention=CONVENTION
        )
        d = Device(project)
        state = d.solve(0, 1)
        ac = LinearResponse(d, state)
        _, holes, *_ = d.fields(state.variables)
        rhs = np.zeros_like(ac.drive)
        # Drive the right terminal by 1 V. To cancel only the explicit
        # voltage term in the linearized hole exchange, move it to the RHS.
        rhs[-3] = 1 / d.vt
        rhs[-1] = Q * project.right_contact[1] * holes[-1] / d.vt
        omega = 2 * np.pi * FREQUENCY

        def cg(y, omega=omega):
            return [y.imag * 1e9 / omega, y.real]

        def reference(archive, folder=folder):
            with np.load(folder / archive) as source:
                rows = source["cf"]
                (row,) = rows[rows[:, 0] == FREQUENCY]
                return row[1:3].tolist()

        yield (
            label,
            {
                "native": reference("native.npz"),
                "native_reflected": reference("reflected.npz"),
                "helioloop": cg(ac.admittance(FREQUENCY)),
                "diagnostic_omitted_right_hole_drive": cg(ac._response(omega, rhs)),
            },
        )


def thermal_jobs():
    for key, project in cases():
        if "-" not in key:
            for t in (250, 370):
                yield f"{key}{t}", replace(project, spectrum=()), t, False, 1


def frequency_jobs():
    silicon = next(cases())[1]
    dark = replace(silicon, spectrum=())
    for light in (0, 1):
        for mirror in (0, 1):
            for bias in (1, -1):
                yield (
                    f"case{light}{mirror}{bias}",
                    silicon if light else dark,
                    300,
                    mirror,
                    bias,
                )
    for side in ("left", "right"):
        for carrier, speeds in (("n", (1e4, 1e7)), ("p", (1e7, 1e4))):
            project = replace(dark, **{f"{side}_contact": speeds})
            for mirror in (0, 1):
                yield f"{side}{carrier}{mirror}", project, 300, mirror, 1


def native_batch(base, exe, template, jobs, thermal, *, save_dc=False, fixed_mesh=()):
    base.mkdir()
    for f in exe.parent.iterdir():
        if f.is_file() and (f == exe or f.suffix.lower() in (".uir", ".dll", ".txt")):
            shutil.copy2(f, base / f.name)
        if f.is_dir() and f.name in (
            "def",
            "script",
            "generation",
            "spectrum",
            "absorption",
            "filter",
            "grading",
            "materials",
            "occupation",
            "optcapt",
            "scaling",
            "measurements",
        ):
            shutil.copytree(f, base / f.name)
    (base / "results").mkdir()
    body = "// SCAPS script\nset quitscript.quitSCAPS\nset script_display_mode.fully_suppressed\n"
    for label, p, temp, mirror, bias in jobs:
        if mirror:
            p = replace(
                p,
                layers=p.layers[::-1],
                left_contact=p.right_contact,
                right_contact=p.left_contact,
            )
        text = set_field(deck(p, template), "voltage V applied to", str(bias))
        if label in fixed_mesh:
            text = set_field(text, "recalculate mesh", "0")
        text = set_field(text, "illuminated from", "left")
        (base / f"def/{label}.def").write_text(text, "latin1")
        body += f"""load definitionfile {label}.def
clear actions
action workingpoint.temperature {temp}
action workingpoint.voltage 0
action workingpoint.frequency {FREQUENCY}
"""
        if p.spectrum:
            _, photons = p.spectrum[0]
            x = np.linspace(0, sum(layer.width_um for layer in p.layers), 801)
            alpha = p.layers[0].alpha
            gen = photons * alpha * np.exp(-alpha * x * 1e-4) * 1e6
            np.savetxt(
                base / f"generation/{label}.gen",
                np.c_[x, gen[::-1] if mirror else gen],
                fmt=["%.11f", "%.9E"],
                delimiter="\t",
                header="HelioLoop monochromatic generation\nx (um)\tGeh (#/m3.s)",
                comments="> ",
            )
            body += f"action light\naction generationfile {label}.gen\naction generationfromfile.attenuation 100\n"
        else:
            body += "action dark\n"
        if thermal:
            body += f"calculate equilibrium_only\nsave results.eb {label}.eb\n"
        else:
            body += f"""action cf.docf
action cf.startf 1000
action cf.stopf {FREQUENCY}
action cf.points.per.decade 2
calculate singleshot
save results.cf {label}.cf
save results.ac {label}.ac
"""
            if save_dc:
                body += f"save results.eb {label}.eb\n"
    script = base / "script/check.script"
    script.write_text(body + "set quitscript.quitSCAPS\n", encoding="ascii")
    result = subprocess.run(
        [str(base / exe.name), script.name],
        check=False,
        cwd=base,
        timeout=240,
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
    )
    if result.returncode not in (0, 6):
        raise RuntimeError(f"Reference program exit {result.returncode}")
    return {
        "script_sha256": sha256(script.read_bytes()).hexdigest(),
        "exit": result.returncode,
    }


def fit_temperatures(root):
    for label, p, t, _, _ in thermal_jobs():
        path = root / "temp/results" / f"{label}.eb"
        z = table(path, "i\t")
        layer = p.layers[0]
        stats = {"nodes": len(z), "T_K": t}
        for key, values, energy, dos in [
            ("electron", z[:, 7], z[:, 3] - z[:, 4], layer.nc),
            ("hole", z[:, 8], z[:, 5] - z[:, 6], layer.nv),
        ]:
            slope, intercept = np.polyfit(np.log(values), energy, 1)
            stats[key] = {
                "inferred_vt_V": -slope,
                "error_V": -slope - 0.0259 * t / 300,
                "dos_relative_error": np.exp(-intercept / slope)
                / dos
                / (t / 300) ** 1.5
                - 1,
            }
        yield label, stats


def native_ac(root):
    for label, p, _, mirror, bias in frequency_jobs():
        path = root / "freq/results" / f"{label}.ac"
        text = path.read_text("latin1")
        if (
            float(re.search(r"Calculation at actual bias voltage\s+(\S+)", text)[1])
            != 0
            or float(re.search(r"Calculation at actual frequency\s+(\S+)", text)[1])
            != FREQUENCY
        ):
            raise ValueError(f"Wrong AC working point in {label}")
        # The native C-f export appends earlier shots. Use only the final block.
        last = (
            path.with_suffix(".cf")
            .read_text("latin1")
            .split("Simulation of C-f curves")[-1]
        )
        if f"{label}.def" not in last or f"{label}.def" not in text:
            raise ValueError(f"Wrong reference deck in {label}")
        rows = np.array(
            [list(map(float, line.split())) for line in last.strip().splitlines()[-5:]]
        )
        if not np.allclose(rows[:, 0], np.logspace(3, 5, 5), rtol=1e-8):
            raise ValueError(f"Wrong frequency sweep in {label}")
        r = table(path, "i\t")[-1]
        z = complex(*rows[-1, 3:5])
        speeds = p.left_contact if mirror else p.right_contact
        point = {
            "n_left": not mirror,
            "light": bool(p.spectrum),
            "bias_setting": bias,
            "right_speeds_cm_s": list(speeds),
            "cf": rows[:, :5].tolist(),
            "real_inverse_Z_S_cm2": (1 / z).real,
            "right_psi_Fn_Fp_re_thermal": r[10:16:2].tolist(),
            "right_jp_mA_cm2": r[4:6].tolist(),
            "right_displacement_mA_cm2": r[6:8].tolist(),
        }
        if not mirror and not p.spectrum:
            point.update(
                abs_relative_p_from_potentials=abs(complex(*(r[10:12] + r[14:16]))),
                abs_relative_p_from_current=np.linalg.norm(r[4:6])
                * 1e-3
                / (Q * speeds[1] * abs(p.layers[-1].doping)),
                p_im_over_re=r[19] / r[18],
            )
        yield label, point


def rea_comparisons(root, rea, results):
    """Compare only normalized numerical rows to avoid local paths and timestamps."""
    for label in ("case001", "case00-1", "case011"):
        folder = root / label
        folder.mkdir()
        np.savetxt(
            folder / "series.tsv", results[label]["cf"], delimiter="\t", fmt="%.8e"
        )
    for label in ("case00-1", "case011"):
        args = {
            key: {"kind": "path", "path": str(root / name)}
            for key, name in (("left", "case001"), ("right", label))
        }
        cmd = ["node", str(rea), "compare-artifacts", json.dumps(args), "--json"]
        result = json.loads(subprocess.check_output(cmd, timeout=120))
        normalized = result["normalized_result"]
        yield (
            label,
            {
                "provider": result["provider"],
                "status": normalized["status"],
                "summary": normalized["summary"],
                "evidence_id": result["evidence_id"],
            },
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--template", type=Path)
    parser.add_argument("--rea", type=Path, help="Optional local scripts/rea.mjs")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = {
        "frequency_Hz": FREQUENCY,
        "cg_units": ["nF/cm2", "S/cm2"],
        "sensitivity": dict(sensitivity()),
    }
    if args.exe or args.template or args.rea:
        if not args.exe or not args.template:
            parser.error("Native reproduction needs --exe and --template")
        with TemporaryDirectory(prefix="hl_diag_") as tmp:
            root = Path(tmp)
            report["sha256"] = {
                k: sha256(v.read_bytes()).hexdigest()
                for k, v in [("reference", args.exe), ("template", args.template)]
            }
            for key, jobs in (("temp", thermal_jobs), ("freq", frequency_jobs)):
                report[key] = native_batch(
                    root / key, args.exe.resolve(), args.template, jobs(), key == "temp"
                )
            report["thermal"] = dict(fit_temperatures(root))
            report["cf_columns"] = [
                "f_Hz",
                "C_nF_cm2",
                "G_S_cm2",
                "Z_re_ohm_cm2",
                "Z_im_ohm_cm2",
            ]
            report["ac"] = dict(native_ac(root))
            if args.rea:
                report["rea_vs_case001"] = dict(
                    rea_comparisons(root, args.rea, report["ac"])
                )
    output = json.dumps(report, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(output + "\n", encoding="utf-8")
    else:
        print(output)


if __name__ == "__main__":
    main()
