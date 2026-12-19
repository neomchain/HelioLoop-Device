"""Inverse two-port test on separate measured current-source sweeps."""

import json
from pathlib import Path
import numpy as np
from helioloop_device import PortMap
from validation.experimental import check as lab

HERE = Path(__file__).parent
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))


def measure(device, diagonal="main", stride=1):
    va, vb, ja, jb = lab._maps(device, "J")
    model = PortMap(
        va[::stride, 0],
        vb[0, ::stride],
        ja[::stride, ::stride] * 0.001,
        jb[::stride, ::stride] * 0.001,
        diagonal=diagonal,
    )
    ja, jb, va, vb = lab._maps(device, "V")
    series = device == lab.WB
    if series:
        branch = (ja == -jb) & (jb >= 0) & np.isfinite(va + vb)
        keep = branch & (va >= vb)
        vstack = (va - vb)[branch]
        order = np.argsort(vstack)
        jsc = np.interp(0, vstack[order], jb[branch][order])
    else:
        keep = (ja >= 0) & (jb >= 0) & (va <= 0) & (vb <= 0)
    j = np.c_[ja[keep], jb[keep]]
    v = np.c_[va[keep], vb[keep]]
    solution = model.invert(j / 1000)
    ok = solution.covered
    diff = solution.voltage - v
    power = np.max(-np.sum(v * j, axis=1))
    if not np.any(ok):
        raise ValueError("No uniquely invertible measured points")
    model_sampled = np.max(-np.sum(solution.voltage[ok] * j[ok], axis=1))
    errors = dict(generating_coverage_min=float(np.mean(ok)))
    if series:
        op = model.series_maximum()
        err = diff[:, 0] - diff[:, 1]
        interior = (j[:, 1] >= 0.1 * jsc) & (j[:, 1] <= 0.9 * jsc)
        errors.update(
            Voc_V=abs(err[(j == 0).all(axis=1)].item()),
            voltage_rmse_V=lab._rmse(err[ok]),
            interior_voltage_rmse_V=lab._rmse(err[ok & interior]),
        )
    else:
        op = model.maximum_power()
        errors.update(
            VA_rmse_V=lab._rmse(diff[ok, 0]), VB_rmse_V=lab._rmse(diff[ok, 1])
        )
    errors["PCE_pp"] = abs(op["Pmp_W_cm2"] * 1000 - power)
    limits = LIMITS["WB417_series" if series else "MS874_shared"]
    if set(errors) != set(limits) or not np.isfinite(list(errors.values())).all():
        raise ValueError("Invalid coupled comparison")
    failed = [
        k
        for k, x in errors.items()
        if (x < limits[k] if k.endswith("_min") else x > limits[k])
    ]
    return dict(
        samples=len(ok),
        covered=int(ok.sum()),
        ambiguous_mA_cm2=j[solution.ambiguous].tolist(),
        outside_mA_cm2=j[~ok & ~solution.ambiguous].tolist(),
        measured_grid_peak_mW_cm2=power,
        model_sampled_peak_mW_cm2=model_sampled,
        model_continuous_peak_mW_cm2=op["Pmp_W_cm2"] * 1000,
        metrics=errors,
        failures=failed,
    )


def run():
    lab.verify_sources()
    main = {name: measure(name) for name in (lab.WB, lab.MS)}
    sensitivity = {
        f"{name}_{diag}_{stride}": measure(name, diag, stride)
        for name in main
        for diag, stride in (("other", 1), ("main", 2), ("other", 2))
    }
    return dict(
        passed=not any(x["failures"] for x in main.values()),
        primary=main,
        sensitivity=sensitivity,
    )


if __name__ == "__main__":
    report = run()
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(int(not report["passed"]))
