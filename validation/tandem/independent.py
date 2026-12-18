"""Circuit checks with independent operating point equations.

All currents are delivered magnitudes in A/cm² here. Only the sampled
calculations use the production circuit assembly and maximum power helpers.
"""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, root

from helioloop_device.analysis import LinearResponse, metrics
from helioloop_device.engine import HC, Device, Q
from helioloop_device.tandem import (
    perovskite_silicon,
    series_curve,
    shared_contact,
    simulate_tandem,
)

CRITERIA = json.loads(Path(__file__).with_name("criteria.json").read_text())
R = 0.5  # Ω cm², in series for 2T and on the return for 3T


def solve_pair(equations, initial):
    solution = root(equations, initial, tol=1e-11)
    if not solution.success or np.max(abs(solution.fun)) > 1e-8:
        raise ArithmeticError(
            f"Operating point failed: {solution.message}, residual {solution.fun}"
        )
    return solution.x


def mixed_diode():
    n = CRITERIA["mixed_diode"]["voltage_intervals"]
    iph = 0.022
    j0 = np.array([1e-8, 3e-9])
    a = np.array([0.05, 0.04])
    rs = np.array([0.5, 0.25])
    # Sample at uniformly spaced internal diode voltages. The independent
    # solution uses the exact inverse functions in delivered current.
    u = np.linspace(0, 1.02, n + 1)[:, None] * a * np.log1p(iph / j0)
    i = iph - j0 * np.expm1(u / a)
    v = u - i * rs
    curves = [np.column_stack([v[:, k], -i[:, k]]) for k in range(2)]

    def voltage(i):
        return a * np.log1p((iph - i) / j0) - rs * i

    def dp(i):
        return voltage(i) - i * (rs + a / (j0 + iph - i))

    def series(i):
        return dp(i).sum() - 2 * R * i

    def shared(i):
        return dp(i) - 2 * R * i.sum()

    # Diode branch power is strictly concave. Each interior stationary
    # point below is thus the unique global optimum on its generating range.
    i2 = brentq(series, 0, iph, xtol=1e-15)
    i4 = np.array(
        [brentq(lambda i, k=k: dp(i)[k], 0, iph, xtol=1e-15) for k in range(2)]
    )
    i3 = solve_pair(shared, i4)
    exact = np.array(
        [
            i2 * (voltage(i2).sum() - R * i2),
            i3 @ voltage(i3) - R * i3.sum() ** 2,
            i4 @ voltage(i4),
        ]
    )
    curve = series_curve(curves, interconnect=R)
    delivered = -curve[:, 1]
    expected_v = voltage(delivered[:, None]).sum(axis=1) - R * delivered
    common = shared_contact(curves, R)
    observed = np.array(
        [
            metrics(curve, 0.1)["Pmp_W_cm2"],
            common["Pmp_W_cm2"],
            sum(metrics(c, 0.1)["Pmp_W_cm2"] for c in curves),
        ]
    )
    load = -np.array([common["top_J_A_cm2"], common["bottom_J_A_cm2"]])
    branch_v = np.array([np.interp(-x, c[:, 1], c[:, 0]) for x, c in zip(load, curves)])
    loss = common["contact_loss_W_cm2"]
    errors = {
        "series_curve_max_V": float(np.max(abs(expected_v - curve[:, 0]))),
        "stationarity_max_V": float(np.max(abs(np.r_[series(i2), shared(i3), dp(i4)]))),
        "power_absolute_W_cm2": float(np.max(abs(observed - exact))),
        "power_closure_absolute_W_cm2": float(
            max(
                abs(load @ branch_v - loss - observed[1]),
                abs(loss - R * common["common_J_A_cm2"] ** 2),
            )
        ),
        "shared_current_absolute_A_cm2": float(
            max(np.max(abs(i3 - load)), abs(common["common_J_A_cm2"] - load.sum()))
        ),
    }
    return report("mixed_diode", errors, observed, exact)


def operating_point(device):
    """Direct device solves and local slope, with continuation from the nearest state."""
    if device.project.series:
        raise ValueError("Explicit terminal voltage is required")
    states = {0.0: device.solve(0.0)}

    def evaluate(v):
        if v not in states:
            nearest = min(states, key=lambda u: abs(v - u))
            states[v] = device.solve(v, previous=states[nearest])
        state = states[v]
        conductance = LinearResponse(device, state).admittance(0).real
        return -device.terminal(state)[1], 1 / conductance

    return evaluate, float(np.ptp(device.currents(states[0.0])))


def device_pair():
    top, bottom = perovskite_silicon()

    # Reconstruct the transmitted spectrum directly for this particular
    # reflection-free stack with piecewise constant step absorption.
    def transmittance(wl):
        return np.exp(
            -sum(
                l.alpha * l.width_um * 1e-4 for l in top.layers if HC / (Q * wl) >= l.eg
            )
        )

    spectrum = tuple((wl, flux * transmittance(wl)) for wl, flux in top.spectrum)
    solvers, spread = zip(
        *(operating_point(Device(p)) for p in (top, replace(bottom, spectrum=spectrum)))
    )

    def data(v):
        return np.array([f(x) for f, x in zip(solvers, v)]).T

    def series(v):
        i, r = data(v)
        return np.array([(i[0] - i[1]) / 0.02, v.sum() - i.mean() * (r.sum() + 2 * R)])

    def shared(v):
        i, r = data(v)
        return v - i * r - 2 * R * i.sum()

    # Invert each differential conductance for dV/dI at the *actual* load.
    # Independent MPPs are bracketed near the knees, away from the flat Jsc region.
    def single(solver, lo, hi):
        def stationary(v):
            i, r = solver(v)
            return v - i * r

        return brentq(stationary, lo, hi, xtol=1e-10)

    v4 = np.array([single(solvers[0], 0.9, 1.35), single(solvers[1], 0.25, 0.56)])
    v3 = solve_pair(shared, v4)
    v2 = solve_pair(series, v4)
    i2, i3, i4 = [data(v)[0] for v in (v2, v3, v4)]
    exact = np.array(
        [v2 @ i2 - R * i2.mean() ** 2, v3 @ i3 - R * i3.sum() ** 2, v4 @ i4]
    )
    n = CRITERIA["device"]["voltage_points"]
    sampled = [
        simulate_tandem(
            (top, bottom), terminals=t, points=n, interconnect=R if t != 4 else 0.0
        )
        for t in (2, 3, 4)
    ]
    observed = np.array([result.metrics["Pmp_W_cm2"] for result in sampled])
    errors = {
        "independent_MPP_absolute_W_cm2": float(np.max(abs(observed - exact))),
        "series_current_absolute_A_cm2": float(
            np.max(abs(i2 - sampled[0].metrics["Jmp_delivered_A_cm2"]))
        ),
        "short_circuit_spread_A_cm2": max(spread),
    }
    return report("device", errors, observed, exact)


def report(case, errors, observed, exact):
    keys = ("2T", "3T", "4T")
    return {
        "direct_W_cm2": dict(zip(keys, exact.tolist())),
        "sampled_W_cm2": dict(zip(keys, observed.tolist())),
        "errors": errors,
        "pass_by_quantity": {
            k: bool(e <= CRITERIA[case][k]) for k, e in errors.items()
        },
    }


def validate():
    return {"mixed_diode": mixed_diode(), "device": device_pair()}


if __name__ == "__main__":
    results = validate()
    print(json.dumps(results, indent=2, allow_nan=False))
    raise SystemExit(
        int(not all(all(r["pass_by_quantity"].values()) for r in results.values()))
    )
