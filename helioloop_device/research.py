"""Reproducible, JSON-compatible numerical studies. No network or model inference."""

from dataclasses import replace
from itertools import product
import json
from pathlib import Path
import sqlite3
import numpy as np
from scipy.optimize import least_squares, minimize
from .analysis import with_parameter, sweep, metrics
from .engine import Device
from .model import Project
from .measurements import _vector


def configure(project, changes):
    """Keys are project fields or zero-based layer.field, e.g. '1.width_um'."""
    for key, value in changes.items():
        if isinstance(value, (bool, str)) or not np.isfinite(value):
            raise ValueError(f"Non-numeric setting for {key}")
        layer, dot, name = key.rpartition(".")
        if dot and (not layer.isdigit() or int(layer) >= len(project.layers)):
            raise ValueError(f"Invalid layer in {key}")
        if dot:
            active = project.layers[int(layer)]
            if any(
                p.parameter == name
                or (name == "doping" and p.parameter in ("donors", "acceptors"))
                for p in getattr(active, "profiles", ())
            ):
                raise ValueError(f"Remove the overriding profile before varying {key}")
            if name == "alpha" and (
                active.absorption_table
                or active.refractive_index
                or project.generation_profile
            ):
                raise ValueError(
                    "Tabulated optics or imported generation overrides alpha"
                )
        project = with_parameter(project, int(layer) if dot else None, name, value)
    return project


def combinations(axes, mode="grid", *, seed=0, samples=32):
    """Cartesian product, lockstep values or independent continuous uniform intervals."""
    if not axes:
        raise ValueError("Supply at least one parameter axis")
    vals = [_vector(seq, key).tolist() for key, seq in axes.items()]
    if mode == "grid":
        points = product(*vals)
    elif mode == "paired":
        if len(set(map(len, vals))) != 1:
            raise ValueError("Paired axes require equal lengths")
        points = zip(*vals)
    elif mode == "uniform":
        if (
            type(samples) is not int
            or samples < 1
            or any(len(row) != 2 or row[0] >= row[1] for row in vals)
        ):
            raise ValueError("Uniform samples require a count and increasing bounds")
        low, high = np.asarray(vals).T
        points = (
            np.random.default_rng(seed)
            .uniform(low, high, (samples, len(vals)))
            .tolist()
        )
    else:
        raise ValueError("Choose grid, paired, or uniform")
    for row in points:
        yield dict(zip(axes, row))


def _evaluator(project, biases, light):
    biases = _vector(biases, "biases", size=2)
    if not np.all(np.diff(biases) > 0):
        raise ValueError("Use strictly increasing internal biases")
    # The DC solution at fixed internal V is independent of the external network.
    last, base, power = None, None, None

    def evaluate(changes):
        nonlocal last, base, power
        p = configure(project, changes)
        bare = replace(p, series=0.0, shunt_conductance=0.0)
        if last != bare:
            d = Device(bare)
            base, _ = sweep(d, biases, light)
            power, last = d.incident * light, bare
        current = base[:, 1] + p.shunt_conductance * base[:, 0]
        external = base[:, 0] + p.series * current
        if np.any(np.diff(external) <= 0):
            raise ValueError("Nonmonotone terminal curve")
        return np.column_stack([external, current]), power

    return evaluate


def scan(project, biases, axes, mode="grid", *, light=1.0, seed=0, samples=32):
    evaluate = _evaluator(project, biases, light)
    for change in combinations(axes, mode, seed=seed, samples=samples):
        curve, power = evaluate(change)
        yield dict(
            parameters=change, metrics=metrics(curve, power), curve=curve.tolist()
        )


def _coordinates(bounds):
    if not bounds:
        raise ValueError("Supply parameter bounds")
    box = np.asarray(list(bounds.values()), float)
    if (
        box.shape != (len(bounds), 2)
        or not np.all(np.isfinite(box))
        or np.any(box[:, 0] >= box[:, 1])
    ):
        raise ValueError("Each parameter needs a finite [lower, upper] pair")
    return lambda x: dict(
        zip(bounds, (box[:, 0] + x * (box[:, 1] - box[:, 0])).tolist())
    )


def optimize_power(project, biases, bounds, *, light=1.0, maxiter=50):
    """Bounded local optimization in scaled coordinates. Reports optimizer status."""
    decode, evaluate = _coordinates(bounds), _evaluator(project, biases, light)

    def target(x):
        return -1000 * metrics(*evaluate(decode(x)))["Pmp_W_cm2"]

    fit = minimize(
        target,
        np.full(len(bounds), 0.5),
        method="L-BFGS-B",
        bounds=[(0.0, 1.0)] * len(bounds),
        options=dict(maxiter=maxiter, eps=1.0e-5),
    )
    best = decode(fit.x)
    curve, power = evaluate(best)
    return dict(
        parameters=best,
        metrics=metrics(curve, power),
        curve=curve.tolist(),
        converged=bool(fit.success),
        message=str(fit.message),
        evaluations=int(fit.nfev),
    )


def fit_jv(project, biases, bounds, measured, *, light=1.0, max_evaluations=100):
    """Unweighted least squares, terminal V and A/cm², with no extrapolation."""
    v, j = np.asarray(measured, float).T
    if (
        v.ndim != 1
        or len(np.unique(v)) <= len(bounds)
        or not np.all(np.isfinite(v + j))
        or np.ptp(v) <= 0
    ):
        raise ValueError(
            "Supply finite observed [terminal_V, J_A_cm2] rows at distinct voltages"
        )
    decode, evaluate = _coordinates(bounds), _evaluator(project, biases, light)

    def residual(x):
        curve, _ = evaluate(decode(x))
        if min(v) < curve[0, 0] or max(v) > curve[-1, 0]:
            raise ValueError(
                "Increase internal sweep range to span every measurement at all trial settings"
            )
        return 1e3 * (np.interp(v, *curve.T) - j)

    sol = least_squares(
        residual,
        np.full(len(bounds), 0.5),
        bounds=(0.0, 1.0),
        max_nfev=max_evaluations,
        diff_step=1.0e-5,
        gtol=1.0e-9,
    )
    return dict(
        parameters=decode(sol.x),
        converged=bool(sol.success),
        message=str(sol.message),
        rmse_A_cm2=float(np.sqrt(np.mean(sol.fun**2)) / 1e3),
        evaluations=sol.nfev,
        singular_values=np.linalg.svd(sol.jac, compute_uv=False).tolist(),
        terminal_V=v.tolist(),
        measured_A_cm2=j.tolist(),
        predicted_A_cm2=(j + sol.fun / 1e3).tolist(),
    )


def energy_yield(project, biases, intervals):
    """Independent steady-state intervals, duration in hours, ideal instantaneous MPP."""
    rows = []
    total = 0.0
    for item in intervals:
        hours, light, temp = (
            item["hours"],
            item["light"],
            item.get("temperature", project.temperature),
        )
        if not np.all(np.isfinite([hours, light])) or hours <= 0 or light < 0:
            raise ValueError("Use positive hours and nonnegative illumination")
        p = replace(project, temperature=temp)
        if "spectrum" in item:
            if p.generation_profile:
                raise ValueError(
                    "Remove the external generation profile before varying spectrum"
                )
            p = replace(p, spectrum=tuple(map(tuple, item["spectrum"])))
        power = (
            metrics(*_evaluator(p, biases, light)({}))["Pmp_W_cm2"] if light else 0.0
        )
        total += 10 * power * hours
        rows.append(
            dict(
                hours=hours,
                light=light,
                temperature_K=temp,
                Pmp_W_cm2=power,
                cumulative_kWh_m2=total,
            )
        )
    if not rows:
        raise ValueError("Supply at least one interval")
    return rows


def study(project, spec):
    """Dispatch only explicit numerical operations. Unknown settings raise errors."""
    options = dict(spec)
    kind = options.pop("kind")
    if kind == "scan":
        return list(scan(project, **options))
    if kind == "fit":
        return fit_jv(project, **options)
    if kind == "optimize":
        return optimize_power(project, **options)
    if kind == "yield":
        return energy_yield(project, **options)
    raise ValueError("Choose scan, fit, optimize or yield")


class Queue:
    """SQLite measurement log. One atomic transaction per job, rollback on interruption."""

    def __init__(self, path):
        self.path = Path(path)
        with self._connect() as con:
            con.execute("""CREATE TABLE IF NOT EXISTS jobs (
                id INTEGER PRIMARY KEY, input TEXT NOT NULL, status TEXT NOT NULL DEFAULT 'pending',
                result TEXT, created TEXT DEFAULT CURRENT_TIMESTAMP, completed TEXT)""")

    def _connect(self):
        return sqlite3.connect(self.path, timeout=5)

    def submit(self, project, spec):
        raw = json.dumps(dict(project=project.to_dict(), study=spec), allow_nan=False)
        with self._connect() as con:
            return con.execute("INSERT INTO jobs(input) VALUES (?)", (raw,)).lastrowid

    def records(self):
        with self._connect() as con:
            for i, status, raw, out, created, completed in con.execute(
                "SELECT id,status,input,result,created,completed FROM jobs ORDER BY id"
            ):
                yield dict(
                    id=i,
                    status=status,
                    created=created,
                    completed=completed,
                    request=json.loads(raw),
                    result=json.loads(out) if out else None,
                )

    def run_next(self):
        with self._connect() as con:
            con.execute("BEGIN IMMEDIATE")
            job = con.execute(
                "SELECT id,input FROM jobs WHERE status='pending' ORDER BY id LIMIT 1"
            ).fetchone()
            if not job:
                return None
            i, raw = job
            try:
                req = json.loads(raw)
                from .experiment import experiment

                result = experiment(Project.from_dict(req["project"]), req["study"])
                status, out = "done", json.dumps(result, allow_nan=False)
            except Exception as exc:
                status, out = (
                    "failed",
                    json.dumps(dict(error=str(exc), exception=type(exc).__name__)),
                )
            con.execute(
                "UPDATE jobs SET status=?,result=?,completed=CURRENT_TIMESTAMP WHERE id=?",
                (status, out, i),
            )
            return i, status
