"""Small-signal observables and an independent ideal radiative limit."""

import numpy as np
from scipy.constants import h, c, Boltzmann as k
from scipy.optimize import brentq
from scipy.integrate import quad
from .analysis import LinearResponse, sweep
from .engine import Q, HC, EPS, Device


def _vector(x, label, *, positive=False, size=1):
    a = np.asarray(x, dtype=float)
    if (
        a.ndim != 1
        or a.size < size
        or not np.all(np.isfinite(a))
        or (positive and np.any(a <= 0))
    ):
        raise ValueError(f"Invalid {label}")
    return a


def spectral_response(project, wavelengths_nm, bias=0.0, light=0.0):
    """Differential EQE and A/W at the chosen internal bias and DC illumination."""
    d = Device(project)
    wavelengths = _vector(wavelengths_nm, "wavelengths", positive=True)
    eqe = LinearResponse(d, d.solve(bias, light)).eqe(wavelengths)
    return dict(
        wavelength_nm=wavelengths, EQE=eqe, responsivity_A_W=eqe * Q * wavelengths / HC
    )


def admittance_scan(project, biases, frequencies, light=0.0):
    """Tabulate long-form Y(V,f) with internal and terminal voltages."""
    bias = _vector(biases, "biases")
    frequencies = _vector(frequencies, "frequencies", positive=True)
    d = Device(project)
    curve, states = sweep(d, bias, light)
    rows = []
    for (v, _), state in zip(curve, states):
        ac = LinearResponse(d, state)
        for f in frequencies:
            y = ac.admittance(f)
            if not np.isfinite(y):
                raise ArithmeticError("Nonfinite admittance")
            rows.append(
                (state.internal_v, v, f, y.real, y.imag, y.imag / (2 * np.pi * f))
            )
    return dict(
        zip(
            (
                "internal_V",
                "terminal_V",
                "frequency_Hz",
                "G_S_cm2",
                "B_S_cm2",
                "C_F_cm2",
            ),
            np.array(rows).T,
        )
    )


def mott_schottky(terminal_V, capacitance_F_cm2, eps_r):
    """One-sided junction approximation with increasing forward voltage."""
    v = _vector(terminal_V, "biases", size=3)
    cap = _vector(capacitance_F_cm2, "capacitances", positive=True)
    if (
        v.size != cap.size
        or not np.isfinite(eps_r)
        or eps_r <= 0
        or not (np.all(np.diff(v) > 0) or np.all(np.diff(v) < 0))
    ):
        raise ValueError(
            "Use a monotonic voltage grid, matched C and positive permittivity"
        )
    inv = cap**-2
    slope = np.gradient(inv, v, edge_order=2)
    # Reject flat regions where the inverse slope would amplify round-off.
    valid = slope < -100 * np.finfo(float).eps * np.max(inv) / np.min(abs(np.diff(v)))
    n = np.full_like(cap, np.nan)
    n[valid] = -2 / (Q * EPS * eps_r * slope[valid])
    return dict(
        terminal_V=v,
        inverse_C2_cm4_F2=inv,
        depth_um=1e4 * EPS * eps_r / cap,
        apparent_cm3=n,
    )


def radiative_limit(gaps_eV, spectrum=None, temperature=300.0):
    """Unit step EQE, front hemisphere radiation and ideal rear mirror, radiative diode."""
    if spectrum is None:
        from .optics import standard_spectrum

        spectrum = standard_spectrum("AM1.5G")
    bins = np.asarray(spectrum, float)
    if bins.ndim != 2 or bins.shape[1] != 2 or not np.all(np.isfinite(bins)):
        raise ValueError("Supply integrated photon bins")
    wl, flux = bins.T
    if (
        not np.isfinite(temperature)
        or temperature <= 0
        or np.any(wl <= 0)
        or np.any(flux < 0)
        or not flux.sum()
    ):
        raise ValueError("Use positive temperature, wavelength and incident power")
    e = HC / wl
    incident = e @ flux
    vt = k * temperature / Q
    rows = []
    for gap in _vector(gaps_eV, "band gaps", positive=True):
        lower = gap / vt
        if lower > 680:
            raise ValueError("Gap exceeds floating point radiation range")
        # Shift the integration variable to avoid losing tiny dark currents.
        integral = quad(
            lambda z: (lower + z) ** 2 * np.exp(-z) / (-np.expm1(-lower - z)), 0, np.inf
        )[0]
        j0 = (
            Q
            * 2
            * np.pi
            * (k * temperature / h) ** 3
            / c**2
            / 1e4
            * np.exp(-lower)
            * integral
        )
        jsc = Q * flux[e >= gap * Q].sum()
        u = np.log1p(jsc / j0)
        um = brentq(lambda x: x + np.log1p(x) - u, 0.0, u) if u else 0.0
        pmp = vt * um * (jsc - j0 * np.expm1(um))
        rows.append(
            (
                gap,
                jsc,
                j0,
                vt * u,
                vt * um,
                pmp,
                pmp / (vt * u * jsc) if u else 0.0,
                100 * pmp / incident,
            )
        )
    return dict(
        zip(
            (
                "gap_eV",
                "Jsc_A_cm2",
                "J0_A_cm2",
                "Voc_V",
                "Vmp_V",
                "Pmp_W_cm2",
                "FF",
                "PCE_percent",
            ),
            np.array(rows).T,
        )
    )
