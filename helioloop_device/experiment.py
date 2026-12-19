"""Data-only measurement protocols shared by the GUI and CLI."""

from dataclasses import replace
import json
from pathlib import Path
import numpy as np
from . import (
    Project,
    Device,
    admittance_scan,
    spectral_response,
    radiative_limit,
    simulate_tandem,
    perovskite_silicon,
    save_table,
    standard_spectrum,
    trace,
    study,
    refine,
    mott_schottky,
)
from .optics import blackbody_spectrum, filter_spectrum


def templates():
    """Examples that can be edited before a run. Tandem and ion demos own their inputs."""
    v = np.linspace(-0.05, 0.62, 25).round(6).tolist()
    bounds = {"series": [0.0, 2.0], "shunt_conductance": [0.0, 0.001]}
    return {
        "J–V and profiles": dict(kind="jv", biases=v, light=1.0, profile_bias=0.0),
        "Spectral response": dict(
            kind="eqe", wavelengths_nm=list(range(350, 1251, 10)), bias=0.0, light=0.0
        ),
        "Admittance": dict(
            kind="admittance",
            biases=[0.0],
            frequencies=np.logspace(1, 7, 31).tolist(),
            light=0.0,
        ),
        "Mott–Schottky": dict(
            kind="mott",
            biases=np.linspace(-0.5, 0.2, 15).round(4).tolist(),
            frequency=1e5,
            eps_r=11.7,
            light=0.0,
        ),
        "Optical balance": dict(kind="optics", spectrum="AM1.5G"),
        "Measured tandem map": dict(
            kind="ports",
            va=[0.0, 0.5, 1.0],
            vb=[0.0, 0.5, 1.0],
            ja=[
                [-0.016, -0.015, -0.014],
                [-0.006, -0.005, -0.004],
                [0.004, 0.005, 0.006],
            ],
            jb=[
                [-0.02, -0.008, 0.004],
                [-0.019, -0.007, 0.005],
                [-0.018, -0.006, 0.006],
            ],
            current=[[-0.01, -0.012], [-0.005, -0.007], [0.0, 0.0]],
        ),
        "Admittance spectrum": dict(
            kind="relaxation",
            bias=0.0,
            light=0.0,
            frequencies=np.logspace(2, 7, 31).tolist(),
            times_s=[1e-7, 1e-6, 1e-5, 1e-4],
        ),
        "Optical defect excitation": dict(
            kind="photoionization",
            layer=0,
            level=dict(charge="donor", density=1e14, tau_n=1.0e-5, tau_p=1.0e-5),
            beam=[[1500, 1e16, 1e-15, 1e-15]],
            bias_V=0.0,
        ),
        "Competing optical defects": dict(
            kind="photoionization",
            layer=0,
            level=[
                dict(charge="donor", density=1e14, offset_ev=0.08),
                dict(charge="acceptor", density=2e13, offset_ev=-0.08),
            ],
            beam=[
                [1500, 1e16, 1e-15, 1e-15, 2e-15, 1e-15],
                [2100, 1e15, 1e-15, 2e-15, 2e-15, 1e-15],
            ],
            bias_V=0.0,
        ),
        "Barrier transmission": dict(
            kind="barrier",
            path=dict(
                channel="intraband",
                carrier="n",
                profile=[[0, 0.22], [2.0, 0.0]],
                mass_ratio=0.25,
            ),
            energies_eV=np.linspace(0, 0.35, 71).tolist(),
        ),
        "Defect conditioning": dict(
            kind="condition",
            layer=0,
            donor=dict(
                density=1.0e14,
                offset_ev=0.08,
                charge="donor",
                tau_n=1.0e-5,
                tau_p=1.0e-5,
            ),
            acceptor=dict(
                density=1.0e14,
                offset_ev=-0.08,
                charge="acceptor",
                tau_n=1.0e-5,
                tau_p=1.0e-5,
            ),
            forward=[dict(attempt_s=2.0e8, activation_eV=0.35, electrons=1)],
            reverse=[dict(attempt_s=1.0e6, activation_eV=0.4)],
            stages=[
                dict(seconds=1.0, steps=4, bias_V=0.25, light=1.0),
                dict(seconds=4.0, steps=4, bias_V=0.0, light=0.0, temperature_K=330.0),
            ],
        ),
        "Blackbody illumination": dict(
            kind="optics",
            blackbody=dict(
                temperature_K=5800.0,
                incident_W_cm2=0.1,
                wavelengths_nm=list(range(280, 4001, 10)),
            ),
            filter=dict(transmission=0.95, minimum_nm=300.0, maximum_nm=1100.0),
        ),
        "Radiative limit": dict(
            kind="limit",
            gaps_eV=np.arange(0.6, 2.61, 0.02).round(4).tolist(),
            spectrum="AM1.5G",
        ),
        "Tandem · series": dict(
            kind="tandem",
            cells="demo",
            terminals=2,
            points=61,
            interconnect=0.0,
            wavelengths=list(range(350, 1251, 20)),
        ),
        "Tandem · shared contact": dict(
            kind="tandem",
            cells="demo",
            terminals=3,
            points=61,
            interconnect=0.5,
            wavelengths=list(range(350, 1251, 20)),
        ),
        "Tandem · independent": dict(
            kind="tandem",
            cells="demo",
            terminals=4,
            points=61,
            wavelengths=list(range(350, 1251, 20)),
        ),
        "Ion scan · demo": dict(kind="transient", demo=True),
        "Ionic impedance": dict(
            kind="ionic_admittance",
            bias=0.0,
            light=0.0,
            species=[
                dict(layer=0, charge=1, density_cm3=1.0e14, diffusivity_cm2_s=1.0e-9)
            ],
            frequencies=np.logspace(-2, 5, 15).tolist(),
        ),
        "Electronic transient": dict(
            kind="transient",
            electronic=True,
            times_s=[0, 1e-8, 2e-8, 5e-8],
            biases=[0.0, 0.01, 0.02, 0.02],
            light=1.0,
            max_step_s=5.0e-9,
        ),
        "Mesh convergence": dict(
            kind="refine", voltage=0.0, light=1.0, rtol=0.001, levels=4
        ),
        "Parameter grid": dict(kind="scan", biases=v, axes=bounds, mode="grid"),
        "Monte Carlo": dict(
            kind="scan", biases=v, axes=bounds, mode="uniform", seed=42, samples=32
        ),
        "Global sensitivity": dict(
            kind="sobol", biases=v, bounds=bounds, seed=42, samples=64
        ),
        "Maximum power": dict(kind="optimize", biases=v, bounds=bounds),
        "Fit a J–V curve": dict(kind="fit", biases=v, bounds=bounds, measured=[]),
        "Energy yield": dict(
            kind="yield",
            biases=v,
            intervals=[
                dict(hours=h, light=s, temperature=t)
                for h, s, t in [
                    (6, 0.0, 290),
                    (4, 0.5, 300),
                    (4, 1.0, 315),
                    (4, 0.5, 300),
                    (6, 0.0, 290),
                ]
            ],
        ),
    }


def _table(rows):
    return {
        key: [row[key] for row in rows] for key in rows[0] if rows[0][key] is not None
    }


def _curve(points):
    return dict(terminal_V=np.asarray(points)[:, 0], J_A_cm2=np.asarray(points)[:, 1])


def _json(data):
    return json.loads(json.dumps(data, default=lambda x: x.tolist(), allow_nan=False))


def experiment(project, request):
    """Run one serializable experiment, returning named tables and scalar metadata."""
    args = dict(request)
    kind = args.pop("kind")
    tables, summary = {}, {}
    if kind == "ports":
        from .ports import PortMap

        currents = np.asarray(args.pop("current"), float)
        series = args.pop("series", False)
        if type(series) is not bool or not len(currents):
            raise ValueError("Use a boolean series flag and one or more query pairs")
        model = PortMap(**args)
        inverse = model.invert(currents)
        summary = model.series_maximum() if series else model.maximum_power()
        summary.update(
            samples=len(currents),
            covered=int(inverse.covered.sum()),
            ambiguous=int(inverse.ambiguous.sum()),
        )
        tables["predictions"] = dict(
            JA_A_cm2=currents[:, 0],
            JB_A_cm2=currents[:, 1],
            VA_V=[
                float(x) if good else None
                for x, good in zip(inverse.voltage[:, 0], inverse.covered)
            ],
            VB_V=[
                float(x) if good else None
                for x, good in zip(inverse.voltage[:, 1], inverse.covered)
            ],
            covered=inverse.covered.astype(int),
            ambiguous=inverse.ambiguous.astype(int),
        )
        return _json(dict(summary=summary, tables=tables))
    if "spectrum" in args or "blackbody" in args or "filter" in args:
        if (kind == "transient" and args.get("demo")) or (
            kind == "tandem" and args.get("cells", [])[:1] != ["current"]
        ):
            raise ValueError(
                "Set the light source on the first cell or use an explicit project instead of a demo."
            )
        if "spectrum" in args and "blackbody" in args:
            raise ValueError("Select one light source")
        source = args.pop("spectrum", project.spectrum)
        if isinstance(source, str):
            source = standard_spectrum(source)
        if "blackbody" in args:
            source = blackbody_spectrum(**args.pop("blackbody"))
        if "filter" in args:
            source = filter_spectrum(source, **args.pop("filter"))
        if project.generation_profile:
            raise ValueError("Remove external G(x) before changing the spectrum")
        project = replace(project, spectrum=tuple(map(tuple, source)))
    if kind == "jv":
        from .analysis import metrics, sweep
        from .measurements import _vector

        biases = _vector(args.pop("biases"), "biases", size=2)
        light = args.pop("light", 1.0)
        bias = args.pop("profile_bias", 0.0)
        if args:
            raise ValueError(f"Unknown J–V options: {', '.join(args)}")
        device = Device(project)
        curve, states = sweep(device, biases, light)
        state = device.solve(
            bias, light, min(states, key=lambda s: abs(s.internal_v - bias))
        )
        tables["jv"] = {**_curve(curve), "internal_V": biases}
        tables["nodes"], tables["faces"] = device.profile(state)
        summary = dict(
            incident_W_cm2=device.incident * light,
            profile_internal_V=bias,
            max_current_spread_A_cm2=max(np.ptp(device.currents(s)) for s in states),
        )
        try:
            summary["metrics"] = metrics(curve, device.incident * light)
        except ValueError as error:
            summary["operating_points_unavailable"] = str(error)
    elif kind == "eqe":
        tables["response"] = spectral_response(project, **args)
    elif kind == "admittance":
        tables["admittance"] = admittance_scan(project, **args)
    elif kind == "relaxation":
        from .spectroscopy import impedance_data, relaxation_spectrum

        times = args.pop("times_s")
        sigma = args.pop("sigma_S_cm2", None)
        if "measurement" in args:
            if (
                len(args) != 1
                or "spectrum" in request
                or "filter" in request
                or "blackbody" in request
            ):
                raise ValueError("Use a measurement or a device operating point")
            data = impedance_data(**args.pop("measurement"))
        else:
            data = admittance_scan(project, [args.pop("bias", 0.0)], **args)
        summary, tables = relaxation_spectrum(
            data["frequency_Hz"],
            data["G_S_cm2"],
            data["B_S_cm2"],
            times,
            sigma_S_cm2=sigma,
        )
        tables["input"] = data
    elif kind == "ionic_admittance":
        from .impedance import ionic_admittance

        tables["impedance"] = ionic_admittance(project, **args)
        summary["max_terminal_mismatch_S_cm2"] = np.max(
            tables["impedance"]["terminal_error_S_cm2"]
        )
    elif kind == "mott":
        f = args.pop("frequency")
        eps = args.pop("eps_r")
        ac = admittance_scan(project, frequencies=[f], **args)
        result = mott_schottky(ac["terminal_V"], ac["C_F_cm2"], eps)
        n = result["apparent_cm3"]
        result["apparent_cm3"] = [float(x) if np.isfinite(x) else None for x in n]
        tables["depletion"] = result
        tables["admittance"] = ac
        summary["excluded_slopes"] = int(np.isnan(n).sum())
    elif kind == "limit":
        table = radiative_limit(
            spectrum=project.spectrum + project.opposite_spectrum,
            temperature=project.temperature,
            **args,
        )
        peak = int(np.argmax(table["PCE_percent"]))
        tables["radiative"] = table
        summary = dict(
            peak_efficiency_percent=table["PCE_percent"][peak],
            gap_eV=table["gap_eV"][peak],
        )
    elif kind == "photoionization":
        from .photoionization import photoionization

        summary, tables = photoionization(project, **args)
    elif kind == "field_emission":
        from .tunneling import field_emission

        device, state, details = field_emission(project, **args)
        v, current = device.terminal(state)
        tables["nodes"], tables["faces"] = device.profile(state)
        tables["exchange"] = dict(
            path=np.arange(len(project.barriers)),
            field_V_cm=details.pop("field_V_cm"),
            transmission=details.pop("transmission"),
        )
        summary = dict(terminal_V=v, J_A_cm2=current, **details)
    elif kind == "barrier":
        from .tunneling import Barrier

        path = Barrier(**args.pop("path"))
        energies = args.pop("energies_eV")
        if args or len(energies) < 2:
            raise ValueError("Specify path and at least two normal energies")
        vt = Device(project).vt
        below, above = path.components(vt)
        summary = dict(
            sub_barrier=below,
            over_barrier=above,
            transmission=below + above,
            thermal_voltage_V=vt,
        )
        tables["transmission"] = dict(
            energy_eV=energies, probability=[path.transmission(e) for e in energies]
        )
    elif kind == "condition":
        from .metastable import condition

        frozen, history = condition(project, **args)
        tables["kinetics"] = history
        summary = dict(
            final_acceptor_fraction=history["acceptor_fraction"][-1],
            conditioned_project=frozen.to_dict(),
        )
    elif kind == "optics":
        if args or project.generation_profile or not project.spectrum:
            raise ValueError(
                "Optical balance requires a spectrum, no external G(x) or extra fields"
            )
        d = Device(project)
        b = trace(d)
        tables["balance"] = dict(
            wavelength_nm=b.wavelength_nm,
            absorbed=b.absorptance.sum(axis=0),
            transmitted=b.transmittance,
            reflected=b.reflectance,
            filtered=b.filter_loss,
            parasitic=b.parasitic.sum(axis=0),
            **{f"layer_{i + 1}": a for i, a in enumerate(b.absorptance)},
        )
        tables["generation"] = dict(depth_um=d.x * 1e4, generation_cm3_s=d.generation)
        tables["illumination"] = dict(
            wavelength_nm=b.wavelength_nm, photons_cm2_s=b.photon_flux
        )
        summary = dict(
            incident_W_cm2=d.incident, worst_balance_error=max(abs(b.residual))
        )
        if project.opposite_spectrum:
            other = trace(d, opposite=True)
            tables["opposite_balance"] = dict(
                wavelength_nm=other.wavelength_nm,
                absorbed=other.absorptance.sum(axis=0),
                transmitted=other.transmittance,
                reflected=other.reflectance,
                filtered=other.filter_loss,
                parasitic=other.parasitic.sum(axis=0),
                photons_cm2_s=other.photon_flux,
                **{f"layer_{i + 1}": a for i, a in enumerate(other.absorptance)},
            )
            summary["worst_balance_error"] = max(
                summary["worst_balance_error"], max(abs(other.residual))
            )
    elif kind == "sobol":
        from .variance import sobol

        tables["sensitivity"] = sobol(project, **args)
        summary["parameters"] = list(args["bounds"])
    elif kind == "refine":
        _, _, rows = refine(project, **args)
        tables["convergence"] = dict(
            level=np.arange(1, len(rows) + 1), J_A_cm2=[j for n, j in rows]
        )
        if not project.mesh_fractions:
            tables["convergence"]["cells_per_layer"] = [n for n, j in rows]
    elif kind == "tandem":
        cells = args.pop("cells")
        if cells == "demo":
            cells = perovskite_silicon()
        else:
            cells = [
                project if item == "current" else Project.from_dict(item)
                for item in cells
            ]
        result = simulate_tandem(cells, **args)
        summary = {
            **result.metrics,
            "subcells": result.submetrics,
            "incident_W_cm2": result.incident,
            "max_current_spread_A_cm2": result.max_current_spread_A_cm2,
        }
        if result.curve is not None:
            tables["series"] = _curve(result.curve)
        for i, curve in enumerate(result.subcells):
            tables[f"cell_{i + 1}"] = _curve(curve)
        if result.eqe:
            tables["eqe"] = dict(
                wavelength_nm=args["wavelengths"],
                **{f"cell_{i + 1}": row for i, row in enumerate(result.eqe)},
            )
    elif kind == "transient":
        from .transient import simulate, example

        if args.pop("demo", False):
            project, defaults = example()
            args = {**defaults, **args}
        profiles = []
        tables["transient"] = simulate(project, **args, snapshots=profiles)
        summary["steps"] = len(tables["transient"]["time_s"])
        if profiles:
            for i, p in enumerate(profiles):
                tables[f"depth_{i:04d}"] = p
    else:
        output = study(project, dict(kind=kind, **args))
        if kind == "scan":
            tables["samples"] = _table(
                [
                    dict(sample=i + 1, **row["parameters"], **row["metrics"])
                    for i, row in enumerate(output)
                ]
            )
            for i, row in enumerate(output):
                tables[f"curve_{i + 1}"] = _curve(row["curve"])
            powers = tables["samples"]["Pmp_W_cm2"]
            summary = dict(
                mean_Pmp_W_cm2=np.mean(powers),
                std_Pmp_W_cm2=np.std(powers),
                samples=len(output),
            )
        elif kind == "fit":
            tables["fit"] = {
                key: output.pop(key)
                for key in ("terminal_V", "measured_A_cm2", "predicted_A_cm2")
            }
            summary = output
        elif kind == "optimize":
            tables["optimum"] = _curve(output.pop("curve"))
            summary = output
        else:
            tables["energy"] = _table(output)
            tables["energy"]["elapsed_h"] = np.cumsum(tables["energy"]["hours"])
            summary = output[-1]
    return _json(dict(summary=summary, tables=tables))


def export_experiment(folder, project, request, result):
    folder = Path(folder)
    folder.mkdir(exist_ok=False, parents=True)
    project.save(folder / "project.json")
    if "conditioned_project" in result["summary"]:
        Project.from_dict(result["summary"]["conditioned_project"]).save(
            folder / "conditioned.json"
        )
    for name, data in (("request", request), ("summary", result["summary"])):
        (folder / (name + ".json")).write_text(
            json.dumps(data, allow_nan=False, indent=2) + "\n", encoding="utf-8"
        )
    for name, table in result["tables"].items():
        if not name.replace("_", "").isalnum():
            raise ValueError("Invalid experiment table name")
        save_table(
            folder / (name + ".csv"),
            {k: np.asarray(v, dtype=float) for k, v in table.items()},
        )
