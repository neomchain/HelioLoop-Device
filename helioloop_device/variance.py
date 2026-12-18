"""Variance decomposition of maximum delivered power under independent inputs."""

import numpy as np

from .analysis import metrics
from .research import _coordinates, _evaluator, configure


def _indices(function, dimensions, samples, seed):
    """Jansen estimators on four independently randomized Sobol designs."""
    from scipy.stats import qmc

    if type(samples) is not int or samples < 16 or samples & (samples - 1):
        raise ValueError("Use a power of two for samples, at least 16")
    if type(seed) is not int or seed < 0:
        raise ValueError("Use a nonnegative integer seed")
    replicates = 4
    rows = samples // replicates
    estimates = np.empty((replicates, 2, dimensions))

    def run(points):
        y = np.fromiter((function(row) for row in points), dtype=float, count=rows)
        if not np.all(np.isfinite(y)):
            raise ValueError("Nonfinite sensitivity response")
        return y

    for r, scramble in enumerate(
        np.random.SeedSequence(seed).generate_state(replicates)
    ):
        design = qmc.Sobol(2 * dimensions, scramble=True, seed=int(scramble))
        a, b = np.split(design.random_base2(rows.bit_length() - 1), 2, axis=1)
        fa, fb = run(a), run(b)
        values = np.concatenate((fa, fb))
        variance = np.var(values)
        if not np.isfinite(variance) or np.sqrt(variance) <= 100 * np.finfo(
            float
        ).eps * np.max(abs(values)):
            raise ValueError(
                "Sensitivity requires resolved nonzero output variance in each replicate"
            )
        # Each hybrid changes just Xi relative to A, and keeps just Xi from B.
        hybrid = a.copy()
        for i in range(dimensions):
            hybrid[:, i] = b[:, i]
            fab = run(hybrid)
            estimates[r, 0, i] = 1.0 - np.mean((fb - fab) ** 2) / (2 * variance)
            estimates[r, 1, i] = np.mean((fa - fab) ** 2) / (2 * variance)
            hybrid[:, i] = a[:, i]
    means = estimates.mean(axis=0)
    se = estimates.std(axis=0, ddof=1) / np.sqrt(replicates)
    return {
        "parameter_index": np.arange(1, dimensions + 1),
        "first_order": means[0],
        "total_order": means[1],
        "first_order_se": se[0],
        "total_order_se": se[1],
    }


def sobol(project, biases, bounds, *, samples=64, seed=0, light=1.0):
    """Sobol indices of Pmp for uniform, independent bounds in insertion order.

    Uses samples * (number of parameters + 2) model evaluations. Four scrambles
    give empirical standard errors. Finite-sample estimates are not clipped.
    """
    if (
        not isinstance(bounds, dict)
        or not bounds
        or not all(isinstance(k, str) for k in bounds)
    ):
        raise ValueError("Supply a dictionary of parameter bounds")
    if not np.isfinite(light) or light <= 0:
        raise ValueError("Power sensitivity requires positive illumination")
    # Reject aliases such as '01.doping' which refer to the same physical input.
    for name in bounds:
        layer, dot, _ = name.partition(".")
        if dot and (not layer.isdecimal() or layer != str(int(layer))):
            raise ValueError("Use canonical zero-based layer indices")
    decode = _coordinates(bounds)
    for extreme in [0.0, 1.0]:
        configure(project, decode(np.full(len(bounds), extreme)))
    evaluate = _evaluator(project, biases, light)

    def power(point):
        return metrics(*evaluate(decode(point)))["Pmp_W_cm2"]

    return _indices(power, len(bounds), samples, seed)
