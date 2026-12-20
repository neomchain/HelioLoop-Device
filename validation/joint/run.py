"""Full-device DC and AC checks for simultaneous transfer and capture."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from helioloop_device import Device, InterfaceTrap, LinearResponse, silicon
from helioloop_device.engine import Q

HERE = Path(__file__).resolve().parent
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf8"))
BIAS = 0.1
LIGHT = 0.25


def project(cells):
    return replace(
        silicon(),
        cells_per_layer=cells,
        thermionic=((2e5, 5e5),),
        interface_traps=(InterfaceTrap(1000, 2000, 300, 500, 0.55, 1e11, "donor"),),
        sheet_charge=(1e10,),
    )


def mirror(p):
    (t,) = p.interface_traps
    return replace(
        p,
        layers=p.layers[::-1],
        rear_illumination=True,
        interface_traps=(
            replace(
                t,
                sn_left=t.sn_right,
                sn_right=t.sn_left,
                sp_left=t.sp_right,
                sp_right=t.sp_left,
            ),
        ),
        left_contact=p.right_contact,
        right_contact=p.left_contact,
    )


def normalized(a, b):
    return float(
        np.max(
            abs(a - b) / (LIMITS["Y_absolute_S_cm2"] + LIMITS["Y_relative"] * abs(b))
        )
    )


def signals(p, bias=BIAS):
    d = Device(p)
    s = d.solve(bias, LIGHT)
    ac = LinearResponse(d, s)
    terms = [ac.terminals(f) for f in LIMITS["frequency_Hz"]]
    y = np.array([t.right for t in terms])
    j = d.currents(s)
    return d, s, j, y, np.array([t.left for t in terms])


def point(p):
    d, s, j, y, left = signals(p)
    _, _, jm, ym, _ = signals(mirror(p), -BIAS)
    details = {}
    n, holes, jn, jp, r = d.fields(s.variables, details)
    source = Q * d.width[1:-1] * (r[1:-1] - LIGHT * d.generation[1:-1])
    charge = holes - n + d.doping + d.fixed_charge + details["interface_charge_cm3"]
    displacement = d.flux_factor * np.diff(s.variables[::3])
    gauss = abs(displacement[-1] - displacement[0] + Q * (charge @ d.width))
    loss = details["interface_cm3_s"] @ d.width
    occ = details["interface_occupation"][d.faces[0] + 1]
    eq = d.equilibrium()
    dark = abs(d.profile(eq)[0]["interface_cm3_s"]) @ d.width
    step = LIMITS["DC_derivative_step_V"]
    current = [
        d.currents(d.solve(BIAS + i * step, LIGHT, s))[-1] for i in (-2, -1, 1, 2)
    ]
    slope = np.dot(current, [1, -8, 8, -1]) / (12 * step)
    slope_error = abs(slope - y[0]) / abs(y[0])
    spread = max(
        np.ptp(j), max(abs(np.diff(jn) - source)), max(abs(np.diff(jp) + source))
    )
    terminal = normalized(left, y)
    symmetry = normalized(ym, y)
    polarity = max(abs(j + jm[::-1]))
    record = {
        "J_A_cm2": float(j[-1]),
        "loss_cm2_s": float(loss),
        "equilibrium_loss_cm2_s": float(dark),
        "occupation": float(occ),
        "net_gauss_C_cm2": float(gauss),
        "current_error_A_cm2": float(spread),
        "reflected_J_error_A_cm2": float(polarity),
        "reflected_Y_limit_ratio": symmetry,
        "Y_left_right_limit_ratio": terminal,
        "slope_relative": float(slope_error),
        "Y_S_cm2": np.column_stack((y.real, y.imag)).tolist(),
    }
    checks = {
        "dark": dark <= LIMITS["equilibrium_loss_cm2_s"],
        "charge": gauss <= LIMITS["max_net_gauss_C_cm2"],
        "continuity": spread <= LIMITS["continuity_A_cm2"],
        "occupation": LIMITS["occupancy_bounds"][0]
        <= occ
        <= LIMITS["occupancy_bounds"][1],
        "reflection": symmetry <= 1 and polarity <= LIMITS["continuity_A_cm2"],
        "terminals": terminal <= 1,
        "derivative": slope_error <= LIMITS["DC_derivative_relative"],
    }
    record["tests"] = {k: bool(v) for k, v in checks.items()}
    return record, np.r_[j[-1], y]


def limits(p):
    (trap,) = p.interface_traps
    dilute = replace(
        trap,
        **{
            k: getattr(trap, k) * 1e-9
            for k in ("density", "sn_left", "sn_right", "sp_left", "sp_right")
        },
    )
    results = {}
    for name, test, ref in [
        (
            "dilute",
            replace(p, interface_traps=(dilute,)),
            replace(p, interface_traps=()),
        ),
        (
            "transparent",
            replace(p, thermionic=((1e15, 1e15),)),
            replace(p, thermionic=()),
        ),
    ]:
        _, _, jt, yt, _ = signals(test)
        _, _, jr, yr, _ = signals(ref)
        a = np.r_[jt[-1], yt]
        b = np.r_[jr[-1], yr]
        error = float(
            max(
                abs(a - b)
                / (LIMITS["limit_absolute"] + LIMITS["limit_relative"] * abs(b))
            )
        )
        results[name] = {"max_limit_ratio": error, "passed": error <= 1}
    return results


def evaluate():
    records, values = zip(*(point(project(mesh)) for mesh in LIMITS["mesh"]))
    changes = abs(np.diff(np.asarray(values), axis=0))
    fine = np.maximum(abs(values[-1]), LIMITS["minimum_current_scale_A_cm2"])
    step = float(np.max(changes[-1] / fine))
    ratio = float(np.min(changes[:-1] / changes[1:]))
    limiting = limits(project(20))
    tests = {
        "all_grids": all(all(r["tests"].values()) for r in records),
        "limits": all(entry["passed"] for entry in limiting.values()),
        "step": step <= LIMITS["fine_step_max_relative"],
        "ratio": ratio >= LIMITS["mesh_min_step_ratio"],
    }
    return {
        "grids": dict(zip(map(str, LIMITS["mesh"]), records)),
        "fine_step_max_relative": step,
        "minimum_ratio": ratio,
        "step_absolute_J_and_Y": changes.tolist(),
        "limits": limiting,
        "tests": tests,
    }


if __name__ == "__main__":
    data = evaluate()
    print(json.dumps(data, allow_nan=False, indent=2))
    raise SystemExit(int(not all(data["tests"].values())))
