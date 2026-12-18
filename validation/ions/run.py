"""Independent blocking electrolyte impedance limits, with frozen criteria."""

import json
from pathlib import Path
import numpy as np
from scipy.constants import epsilon_0, elementary_charge, Boltzmann
from helioloop_device import Layer, Project
from helioloop_device.impedance import IonicResponse
from helioloop_device.transient import Ion

LIMITS = json.loads(Path(__file__).with_name("criteria.json").read_text())
L = 1.0e-4
N = 1.0e14
D = 1.0e-9
eps = epsilon_0 / 100 * 12
vt = Boltzmann * 300 / elementary_charge


def film(count):
    material = Layer(
        "blocking film", 1.0, 0.0, eg=3.5, eps=12, mu_n=0.0001, mu_p=0.0001, traps=()
    )
    return Project(
        "insulating control", (material,), cells_per_layer=count, spectrum=()
    )


def run():
    ion = Ion(0, 1, N, D)
    a = L / 2
    b = elementary_charge * N * a * a / (eps * vt)
    freq = np.logspace(-5, 6, 28)
    c_geo = eps / L
    slab = IonicResponse(film(2), [ion])
    w = 2 * np.pi * freq
    expected = c_geo * (1 + (b / 2) / (2 + b / 2 + 1j * w * a * a / D))
    measured = np.array([slab.admittance(f) for f in freq]) / (1j * w)
    # Continuum solution at vanishing frequency. Fixed number of mobile
    # charges implies an odd potential around the mid-plane.
    length = np.sqrt(eps * vt / (elementary_charge * N))
    continuum = eps / (2 * length * np.tanh(L / (2 * length)))
    low = 1.0e-6
    caps = []
    for cells in [16, 32, 64, 128]:
        y = IonicResponse(film(cells), [ion]).admittance(low)
        caps.append(float(y.imag / (2 * np.pi * low)))
    err = np.abs(np.asarray(caps) / continuum - 1)
    pair = IonicResponse(film(16), [ion, Ion(0, -2, 2.0e13, 4.0e-9)], bias=0.037)
    c = pair.concentration
    electrochemical = np.log(c) + pair.sign * (
        pair.ions.potential @ pair.state.variables
    )
    samples = [pair.response(f) for f in freq]
    errors = dict(
        complex_capacitance_relative=np.max(abs(measured / expected - 1)),
        inventory_relative=np.max(abs(pair.inventory @ c - 1)),
        oscillating_inventory_per_V=max(
            np.max(abs(pair.inventory @ dc)) for _, dc, _ in samples
        ),
        terminal_mismatch_S_cm2=max(e for _, _, e in samples),
        boltzmann_log_spread=max(
            np.ptp(m) for m in np.split(electrochemical, pair.ions.start[1:])
        ),
        low_frequency_mesh_capacitance_relative=err[-1],
        mesh_order_minimum=np.min(np.log2(err[:-1] / err[1:])),
    )
    failures = [
        k
        for k, x in errors.items()
        if not np.isfinite(x)
        or (x < LIMITS[k] if k == "mesh_order_minimum" else not 0 <= x <= LIMITS[k])
    ]
    return dict(
        errors=errors,
        failures=failures,
        continuum_F_cm2=continuum,
        mesh_F_cm2=caps,
        frequency_Hz=freq.tolist(),
        C_real_F_cm2=measured.real.tolist(),
        C_imag_F_cm2=measured.imag.tolist(),
    )


if __name__ == "__main__":
    data = run()
    print(json.dumps(data, indent=2, allow_nan=False))
    raise SystemExit(int(bool(data["failures"])))
