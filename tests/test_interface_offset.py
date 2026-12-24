"""Two-sided interface traps at large band offsets, checked against SCAPS 3.3.12.

Cell: TiO2 / MAPbI3 / Spiro-OMeTAD, AM1.5G, flat bands, 1e11 cm^-2 neutral
midgap interface traps (capture speed 1e3 cm/s) on one side.
"""

import dataclasses

import numpy as np
import pytest

from helioloop_device import Device, Project
from helioloop_device.optics import standard_spectrum


def cell(speed_front, speed_back):
    wavelength, flux = np.array(standard_spectrum("AM1.5G")).T
    spectrum = []
    for low in np.arange(280, 4001, 10):
        inside = (wavelength >= low) & (wavelength < low + 10)
        if flux[inside].sum() > 0:
            spectrum.append([float(low + 5), float(flux[inside].sum())])
    nm = np.arange(280, 4001, 10.0)

    def layer(name, width, doping, eg, chi, eps, nc, nv, mu_n, mu_p, nt, radiative=0.0):
        alpha = 1e5 * np.sqrt(np.maximum(1239.84 / nm - eg, 0))
        tau = 1 / (1e-15 * 1e7 * nt)
        return dict(
            name=name, width_um=width, doping=doping, eg=eg, chi=chi, eps=eps,
            nc=nc, nv=nv, mu_n=mu_n, mu_p=mu_p, radiative=radiative,
            absorption_table=[[float(w), float(a)] for w, a in zip(nm, alpha)],
            traps=[dict(tau_n=tau, tau_p=tau, density=0.0, charge="neutral")],
        )

    def sheet(speed, above_ev):
        return dict(
            sn_left=speed, sn_right=speed, sp_left=speed, sp_right=speed,
            above_ev=above_ev,
        )

    return Project.from_dict(
        dict(
            schema=1, name="offset", method="gummel", max_iterations=300,
            mesh_grading=1.6, spectrum=spectrum,
            layers=[
                layer("TiO2", 0.15, 1e17, 3.2, 4.0, 10.0, 2e18, 1.8e19, 20, 10, 1e15),
                layer("MAPbI3", 0.45, -1e17, 1.55, 3.9, 6.5, 2.2e18, 1e18, 2, 2, 1e14, 1e-10),
                layer("Spiro", 0.15, -1e17, 3.0, 2.2, 3.0, 2.2e18, 1.8e19, 2e-4, 2e-4, 1e15),
            ],
            interface_traps=[sheet(speed_front, 0.725), sheet(speed_back, 0.65)],
        )
    )


@pytest.mark.parametrize(
    "front, back, scaps_jsc",
    [(1e3, 1e-3, 23.08), (1e-3, 1e3, 19.21)],
)
def test_short_circuit_current_matches_scaps(front, back, scaps_jsc):
    device = Device(cell(front, back))
    current = device.terminal(device.solve(0.0, 1.0, None))[1]
    assert -1000 * current == pytest.approx(scaps_jsc, rel=0.015)


def test_no_equilibrium_recombination():
    device = Device(cell(1e3, 1e3))
    state = device.equilibrium()
    assert np.all(device.fields(state.variables)[-1] == 0)
