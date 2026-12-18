"""Analytical slab and terminal balance study. Run with python -m validation.admittance.run."""

import argparse
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.constants import Boltzmann, elementary_charge, epsilon_0

from helioloop_device import (
    Device,
    InterfaceTrap,
    Layer,
    LinearResponse,
    MultiTrap,
    Project,
    Transition,
    Trap,
    silicon,
)
from validation.audit import CASES, HERE

GATES = json.loads(Path(__file__).with_name("criteria.json").read_text())


def continuum(layer, frequency, speed, vt=Boltzmann * 300 / elementary_charge):
    """Symmetric intrinsic slab with equal mobilities and equal exchange rates."""
    sigma = 2 * elementary_charge * layer.mu_n * layer.nc * np.exp(-layer.eg / (2 * vt))
    eps = epsilon_0 * layer.eps / 100.0
    D = vt * layer.mu_n
    omega = 2 * np.pi * frequency
    kappa_sq = sigma / (eps * D)
    k = np.sqrt(kappa_sq + 1j * omega / D)
    L = layer.width_um * 1e-4
    extra = (
        0.0
        if speed is None
        else 2 * kappa_sq * D / (k * k * speed + 1j * omega * k / np.tanh(k * L / 2))
    )
    return (sigma + 1j * omega * eps) / (L + extra)


def slab():
    film = Layer(
        "intrinsic",
        8.0,
        0.0,
        nc=1.0e18,
        nv=1.0e18,
        eg=0.7,
        mu_n=15.0,
        mu_p=15.0,
        traps=(),
    )
    result = {}
    for cells in (32, 64, 128):
        errors = []
        for speed in (0.0, 1.0e3, 1.0e5, None):
            contacts = (speed, speed)
            model = Project(
                "Intrinsic film",
                (film,),
                spectrum=(),
                cells_per_layer=cells,
                left_contact=contacts,
                right_contact=contacts,
            )
            d = Device(model)
            ac = LinearResponse(d, d.equilibrium())
            for frequency in (1.0e2, 1.0e4, 1.0e6, 1.0e8):
                target = continuum(film, frequency, speed)
                y = ac.admittance(frequency)
                errors.append([abs(y / target - 1), abs(y.imag / target.imag - 1)])
        result[cells] = np.max(errors, axis=0)
    return {
        "mesh_max_errors_Y_C": {str(k): v.tolist() for k, v in result.items()},
        "slab_max_complex_relative_128": result[128][0],
        "slab_max_parallel_C_relative_128": result[128][1],
        "slab_min_32_to_64_error_ratio": min(result[32] / result[64]),
        "slab_min_64_to_128_error_ratio": min(result[64] / result[128]),
    }


def ratio(error, reference, key):
    bound = GATES[key + "_relative"] * abs(reference) + GATES[key + "_absolute_S_cm2"]
    return abs(error) / bound


def compare(name):
    project = replace(
        Project.load(HERE / "data" / name / "project.json"),
        statistics_convention="legacy-25.9mV",
    )
    reverse = replace(
        project,
        layers=project.layers[::-1],
        left_contact=project.right_contact,
        right_contact=project.left_contact,
        rear_illumination=True,
    )
    with np.load(HERE / "data" / name / "native.npz") as original:
        if any(original[label].shape != (7, 3) for label in ("cv", "cf")):
            raise ValueError("Incomplete control")
        points = [(v, 1.0e5) for v in original["cv"][:, 0]] + [
            (0.0, f) for f in original["cf"][:, 0]
        ]
    ds = [Device(p) for p in (project, reverse)]
    balance, mirror, voltage, exchange = [], [], [], []
    solves = {}
    previous = [None, None]
    for bias, freq in points:
        if bias not in solves:
            previous = [
                d.solve(v, previous=initial)
                for d, v, initial in zip(ds, (bias, -bias), previous)
            ]
            solves[bias] = [LinearResponse(d, s) for d, s in zip(ds, previous)]
        a, b = [ac.terminals(freq) for ac in solves[bias]]
        for ac, data in zip(solves[bias], (a, b)):
            balance.append(ratio(data.mismatch, data.right, "terminal_balance"))
            voltage.append(abs(data.face_drop_V.sum() - 1))
            # Independently recover the four finite contact currents from
            # the DC endpoint densities and their relative changes.
            n, p, *_ = ac.device.fields(ac.state.variables)
            for node, sign, speeds, jn, jp in (
                (
                    0,
                    -1.0,
                    ac.device.exchange.left_contact,
                    data.left_electron,
                    data.left_hole,
                ),
                (
                    -1,
                    1.0,
                    ac.device.exchange.right_contact,
                    data.right_electron,
                    data.right_hole,
                ),
            ):
                dn = n[node] * data.electron_log_density[node]
                dp = p[node] * data.hole_log_density[node]
                exchange.append(
                    ratio(
                        jn - sign * elementary_charge * speeds[0] * dn,
                        jn,
                        "terminal_balance",
                    )
                )
                exchange.append(
                    ratio(
                        jp + sign * elementary_charge * speeds[1] * dp,
                        jp,
                        "terminal_balance",
                    )
                )
        mirror.append(ratio(a.right - b.right, a.right, "reflected_physical"))
    return {
        "terminal_balance_limit_ratio": np.max(balance),
        "reflected_physical_limit_ratio": np.max(mirror),
        "exchange_limit_ratio": np.max(exchange),
        "voltage_sum_relative": np.max(voltage),
    }


def dynamic():
    """Compare DC perturbations of a biased device with all three defect modes."""
    model = silicon()
    front, back = model.layers
    donor = Trap(2e-6, 7e-6, 0.05, 1e14, "donor")
    center = MultiTrap(
        3.5e13, 1, (Transition(-0.04, 2e-8, 4e-8), Transition(0.04, 4e-8, 2e-8))
    )
    sheet = InterfaceTrap(1000.0, 2000.0, 300.0, 500.0, 0.55, 1e11, "donor")
    model = replace(
        model,
        layers=(replace(front, multivalent=(center,)), replace(back, traps=(donor,))),
        interface_traps=(sheet,),
        cells_per_layer=12,
        left_contact=(None, 2e5),
        right_contact=(3e5, None),
    )
    d = Device(model)
    state = d.solve(0.3, 0.25)
    ac = LinearResponse(d, state)
    step = 0.001

    def current(index):
        return d.terminal(d.solve(state.internal_v + index * step, state.light, state))[
            1
        ]

    slope = (current(-2) - 8 * current(-1) + 8 * current(1) - current(2)) / (12 * step)
    dc = ac.admittance(0.0).real
    # Repeat for a second device with the same DC conditions inside the
    # external circuit. Compare against impedance addition, including phase.
    network = replace(model, series=1.3, shunt_conductance=0.003)
    connected = Device(network)
    external = LinearResponse(connected, connected.solve(state.internal_v, state.light))
    balance, circuit = [], []
    for frequency in (0.0, 1.0, 1e3, 1e5, 1e7):
        result = ac.terminals(frequency)
        balance.append(ratio(result.mismatch, result.right, "terminal_balance"))
        z = network.series + 1.0 / (result.right + network.shunt_conductance)
        circuit.append(abs(external.admittance(frequency) - 1.0 / z))
    return {
        "finite_difference_S_cm2": slope,
        "zero_frequency_S_cm2": dc,
        "dynamic_dc_limit_ratio": ratio(dc - slope, slope, "dynamic_dc"),
        "terminal_balance_limit_ratio": np.max(balance),
        "circuit_absolute_S_cm2": np.max(circuit),
    }


def failures(report):
    """Use the prospective limits, rejecting missing or nonfinite values."""
    failed = []

    def check(case, key, limit=1.0, minimum=False):
        value = case.get(key, np.nan)
        if not np.isfinite(value) or (
            value < limit if minimum else not 0 <= value <= limit
        ):
            failed.append(key)

    for key, bound in GATES.items():
        if key.startswith("slab_"):
            check(report["slab"], key, bound, key.startswith("slab_min_"))
    for name in CASES:
        case = report["controls"][name]
        for key in (
            "terminal_balance_limit_ratio",
            "reflected_physical_limit_ratio",
            "exchange_limit_ratio",
        ):
            check(case, key)
        check(case, "voltage_sum_relative", GATES["voltage_sum_relative"])
    case = report["dynamic"]
    check(case, "dynamic_dc_limit_ratio")
    check(case, "terminal_balance_limit_ratio")
    check(case, "circuit_absolute_S_cm2", GATES["circuit_absolute_S_cm2"])
    return failed


def run():
    report = {
        "slab": slab(),
        "controls": {name: compare(name) for name in CASES},
        "dynamic": dynamic(),
    }
    report["failures"] = failures(report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = run()
    text = json.dumps(report, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(text + "\n", encoding="utf8")
    else:
        print(text)
    raise SystemExit(int(bool(report["failures"])))
