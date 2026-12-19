"""Uniform intrinsic dark film with four independently controlled surface speeds."""

from dataclasses import replace
import json
from pathlib import Path
import numpy as np
from scipy.constants import elementary_charge, epsilon_0
from scipy.linalg import expm
from helioloop_device import Device, LinearResponse
from ..acprobe import probe

HERE = Path(__file__).resolve().parent
LIMITS = json.loads((HERE / "criteria.json").read_text(encoding="utf-8"))


def jobs():
    _, base, work, bias = next(probe.jobs())
    # The film is intrinsic. The work functions fix both boundaries at midgap.
    for name, channels in (
        ("ln4", (0,)),
        ("lp4", (1,)),
        ("rn4", (2,)),
        ("rp4", (3,)),
        ("ln5", (0,)),
        ("lp5", (1,)),
        ("rn5", (2,)),
        ("rp5", (3,)),
        ("lnrp", (0, 3)),
        ("lprn", (1, 2)),
        ("left", (0, 1)),
        ("right", (2, 3)),
    ):
        slow = 1e5 if name.endswith("5") else 1e4
        speeds = tuple(slow if k in channels else 1e7 for k in range(4))
        p = replace(
            base,
            left_contact=speeds[:2],
            right_contact=speeds[2:],
            left_work_function=work[0],
            right_work_function=work[1],
        )
        yield name, p, work, bias


def analytic(project, frequency):
    """Return physical and split-reservoir Y in S/cm². Only for the jobs above."""
    (film,) = project.layers
    (trap,) = film.traps
    length = film.width_um * 1e-4
    vt = probe.VT
    diffusion = film.mu_n * vt
    ni = film.nc * np.exp(-film.eg / (2 * vt))
    beta = elementary_charge * ni * length**2 / (epsilon_0 / 100 * film.eps * vt)
    s = 2j * np.pi * frequency * length**2 / diffusion
    k = length**2 / (2 * (trap.tau_n + trap.tau_p) * diffusion)
    # State = [potential/VT, gradient, dn/ni, dp/ni, Jn, Jp].
    # x in film lengths. Currents in q D ni / L. Drive amplitude = VT.
    system = np.array(
        [
            [0, 1, 0, 0, 0, 0],
            [0, 0, beta, -beta, 0, 0],
            [0, 1, 0, 0, 1, 0],
            [0, -1, 0, 0, 0, -1],
            [0, 0, s + k, k, 0, 0],
            [0, 0, -k, -s - k, 0, 0],
        ]
    )
    transfer = expm(system)
    L, R = np.array([project.left_contact, project.right_contact]) * length / diffusion
    # Unknown left gradient and density perturbations. The current components
    # there are fixed by particle exchange with the grounded metal.
    start = np.zeros((6, 3))
    start[1:4] = np.eye(3)
    start[4, 1], start[5, 2] = L[0], -L[1]
    end = transfer @ start
    equations = np.array([end[0], end[4] + R[0] * end[2], end[5] - R[1] * end[3]])
    rhs = np.array([[1.0, 1.0], [0.0, 0.0], [0.0, R[1]]])
    boundary = start @ np.linalg.solve(equations, rhs)
    return (
        elementary_charge
        * film.mu_n
        * ni
        / length
        * (s / beta * boundary[1] - boundary[4] - boundary[5])
    )


def measurements(raw):
    f, _, _, real, imag = np.array(raw["cf"]).T
    np.testing.assert_allclose(f, probe.GRID, rtol=1e-8)
    v, j = np.array(raw["iv"]).T
    np.testing.assert_allclose(v, np.arange(-2, 3) * 1e-4, atol=1e-10, rtol=0)
    return 1 / (real + 1j * imag), 1e-3 * (j[3:] - j[1::-1]) / (v[3:] - v[1::-1])


def reservoir_response(project, raw):
    """Invert both Robin contact laws in native voltage and current signs.

    For a midgap intrinsic equilibrium, J/(q S ni) is the small-signal
    surface-to-reservoir electrochemical difference in thermal units.
    The spatial file gives conventional current in mA/cm² for a VT drive.
    """
    (film,) = project.layers
    ni = film.nc * np.exp(-film.eg / (2 * probe.VT))
    endpoints = np.asarray(raw["ac_endpoints"])
    np.testing.assert_allclose(endpoints[:, 1], [0, film.width_um], rtol=1e-8)
    np.testing.assert_allclose(
        endpoints[:, 10:12], [[0, 0], [-1, 0]], atol=1e-6, rtol=0
    )
    fnp = endpoints[:, 12:16:2] + 1j * endpoints[:, 13:16:2]
    current = 1e-3 * (endpoints[:, 2:6:2] + 1j * endpoints[:, 3:6:2])
    speed = np.array([project.left_contact, project.right_contact])
    return fnp + np.array([[-1], [1]]) * current / (elementary_charge * speed * ni)


def evaluate():
    records = json.loads((HERE / "native.json").read_text(encoding="utf-8"))["samples"]
    checks = {}
    for label, p, _, _ in jobs():
        measured, secants = measurements(records[label])
        dc, split_dc = analytic(p, 0.0).real
        physical, split = np.array([analytic(p, f) for f in probe.GRID]).T
        mesh = {}
        for cells in (40, 80, 160):
            device = Device(replace(p, cells_per_layer=cells))
            response = LinearResponse(device, device.equilibrium())
            grid = np.r_[0.0, probe.GRID]
            value = np.array([response.admittance(f) for f in grid])
            mesh[str(cells)] = float(max(abs(value / np.r_[dc, physical] - 1)))
        ratio = measured[0].real / secants[0]
        mirror = {"lnrp": "lprn", "lprn": "lnrp", "left": "right", "right": "left"}.get(
            label
        )
        if mirror is None:
            mirror = ("l" if label.startswith("r") else "r") + label[1:]
        mirrored, _ = measurements(records[mirror])
        errors = dict(
            helioloop_complex_relative_160=mesh["160"],
            intrinsic_dc_relative=max(abs(secants / dc - 1)),
            intrinsic_complex_relative=max(abs(measured / physical - 1)),
            intrinsic_dc_to_low_frequency_relative=abs(ratio - 1),
            intrinsic_omitted_drive_counterfactual_relative=max(
                abs(measured / split - 1)
            ),
            physical_mirror_complex_relative=max(abs(measured / mirrored - 1)),
        )
        inferred = reservoir_response(p, records[label])
        checks[label] = dict(
            inferred_drive_at_1MHz=dict(
                real=inferred.real.tolist(), imag=inferred.imag.tolist()
            ),
            dc_S_cm2=dc,
            diagnostic_dc_S_cm2=split_dc,
            native_secants_S_cm2=secants.tolist(),
            native_G_over_secant=ratio,
            mesh_errors=mesh,
            checks={
                k: dict(error=float(v), limit=LIMITS[k], passed=bool(v <= LIMITS[k]))
                for k, v in errors.items()
            },
        )
    return checks


if __name__ == "__main__":
    result = evaluate()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(
        int(any(not x["passed"] for r in result.values() for x in r["checks"].values()))
    )
