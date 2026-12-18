"""Area normalization, signed impedance extraction and passive RC spectra."""

import numpy as np
from scipy.optimize import lsq_linear
from .measurements import _vector


def impedance_data(
    frequencies, real_ohm, imag_ohm, area_cm2, *, convention="exp(+jwt)"
):
    """Convert measured device impedance to signed parallel admittance per unit area."""
    f = _vector(frequencies, "frequencies", positive=True)
    r = _vector(real_ohm, "real impedance")
    x = _vector(imag_ohm, "imaginary impedance")
    if (
        not np.isfinite(area_cm2)
        or area_cm2 <= 0
        or len(f) != len(r)
        or len(f) != len(x)
    ):
        raise ValueError("Use matched data and a positive active area in cm²")
    if convention not in ("exp(+jwt)", "exp(-jwt)"):
        raise ValueError("Unknown phasor convention")
    z = area_cm2 * (r + 1j * (x if convention == "exp(+jwt)" else -x))
    if np.any(z == 0) or not np.all(np.isfinite(z)):
        raise ValueError("Finite nonzero impedance required")
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        y = 1 / z
        omega = 2 * np.pi * f
        cap = y.imag / omega
    if not all(np.isfinite(a).all() for a in (y, omega, cap)):
        raise ValueError("Impedance conversion outside numerical range")
    return dict(
        frequency_Hz=f,
        G_S_cm2=y.real,
        B_S_cm2=y.imag,
        C_F_cm2=cap,
        phase_Y_deg=np.angle(y, deg=True),
        Z_real_ohm_cm2=z.real,
        Z_imag_ohm_cm2=z.imag,
    )


def relaxation_spectrum(frequencies, G_S_cm2, B_S_cm2, times_s, *, sigma_S_cm2=None):
    """Nonnegative parallel capacitance increments at specified relaxation times.

    Error weights are the same for real and imaginary parts within a row.
    Rank and condition refer to the normalized design, before nonnegativity.
    """
    f = _vector(frequencies, "frequencies", positive=True, size=2)
    g = _vector(G_S_cm2, "G")
    b = _vector(B_S_cm2, "B")
    t = _vector(times_s, "times_s", positive=True)
    if len(f) != len(g) or len(f) != len(b) or len(t) + 2 > 2 * len(f):
        raise ValueError(
            "Use aligned observations and at least as many real constraints as unknowns"
        )
    sigma = (
        np.ones_like(f)
        if sigma_S_cm2 is None
        else np.broadcast_to(np.asarray(sigma_S_cm2, float), f.shape)
    )
    if not np.all(np.isfinite(sigma)) or np.any(sigma <= 0):
        raise ValueError("Positive finite measurement errors required")
    jw = 2j * np.pi * f
    basis = np.column_stack([np.ones_like(f), jw, jw[:, None] / (1 + jw[:, None] * t)])
    matrix = np.vstack([basis.real, basis.imag]) / np.tile(sigma, 2)[:, None]
    target = np.r_[g / sigma, b / sigma]
    scales = np.linalg.norm(matrix, axis=0)
    if not np.all(np.isfinite(scales)) or np.any(scales == 0):
        raise ValueError("Invalid design scale")
    design = matrix / scales
    _, s, vh = np.linalg.svd(design, full_matrices=False)
    rank = int(np.sum(s > max(design.shape) * np.finfo(float).eps * s[0]))
    full = rank == len(s)
    fit = lsq_linear(design, target, bounds=(0.0, np.inf), method="bvls", tol=1.0e-13)
    if not fit.success:
        raise ArithmeticError("Passive relaxation fit did not converge")
    theta = fit.x / scales
    predicted = basis @ theta
    residual = predicted - (g + 1j * b)
    stats = dict(
        G_dc_S_cm2=theta[0],
        C_infinity_F_cm2=theta[1],
        rank=rank,
        unknowns=len(s),
        full_rank=full,
        normalized_condition=float(s[0] / s[-1]) if full else None,
        singular_values=s.tolist(),
        weakest_normalized_direction=vh[-1].tolist(),
        max_complex_error_S_cm2=np.max(abs(residual)),
        weighted_residual_norm=np.linalg.norm(residual / sigma),
        uncertainty_provided=sigma_S_cm2 is not None,
    )
    branches = dict(tau_s=t, delta_C_F_cm2=theta[2:])
    if full and sigma_S_cm2 is not None:
        # Unconstrained Gaussian local sensitivity. At an active bound
        # a symmetric confidence interval would be inappropriate.
        std = np.linalg.norm(vh.T / s, axis=1) / scales
        stats.update(linear_G_std_S_cm2=std[0], linear_C_std_F_cm2=std[1])
        branches["linear_delta_C_std_F_cm2"] = std[2:]
    traces = dict(
        frequency_Hz=f,
        G_S_cm2=g,
        G_fit_S_cm2=predicted.real,
        B_S_cm2=b,
        B_fit_S_cm2=predicted.imag,
        error_S_cm2=abs(residual),
    )
    return stats, dict(relaxation=branches, fit=traces)
