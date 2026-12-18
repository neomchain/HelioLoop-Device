"""Local AC coordinates and terminal current bookkeeping."""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import MatrixRankWarning, spsolve

from .engine import ConvergenceError


@dataclass(frozen=True)
class TerminalResponse:
    """Small signals, normalized to one internal volt, with both currents positive to the left."""

    frequency_Hz: float
    left_electron: complex
    left_hole: complex
    left_displacement: complex
    right_electron: complex
    right_hole: complex
    right_displacement: complex
    face_drop_V: np.ndarray
    electron_log_density: np.ndarray
    hole_log_density: np.ndarray
    shunt: float
    series: float

    @property
    def left(self):
        return self.left_electron + self.left_hole + self.left_displacement

    @property
    def right(self):
        return self.right_electron + self.right_hole + self.right_displacement

    @property
    def mismatch(self):
        return abs(self.left - self.right)

    @property
    def admittance(self):
        y = self.right + self.shunt
        return y / (1 + self.series * y)


def solve(matrix, rhs):
    """Equilibrate the distinct units of Poisson, continuity and contact rows."""
    norm = np.asarray(abs(matrix).sum(axis=1)).ravel()
    if np.any(norm <= 0) or not np.isfinite(norm).all():
        raise ConvergenceError("Invalid small-signal equation")
    with warnings.catch_warnings():
        warnings.simplefilter("error", MatrixRankWarning)
        try:
            x = spsolve(diags(1 / norm) @ matrix, rhs / norm)
        except (MatrixRankWarning, RuntimeError) as exc:
            raise ConvergenceError("Singular small-signal system") from exc
    if not np.isfinite(x).all():
        raise ConvergenceError("Nonfinite small-signal response")
    return x


def reference_cut(jac):
    """Choose a weakly coupled interior face to carry the reference shift.

    The voltage reference is arbitrary in the interior. Avoid placing a
    one-volt reference jump at a conductive face, where the majority-carrier
    voltage drop can be much smaller than machine precision.
    """
    coo = jac.tocoo()
    row, col = coo.row, coo.col
    i, j = row // 3, col // 3
    # Sum the off-diagonal transfer sensitivities of both carrier fluxes on
    # both sides, using only the interior contact-free faces and DC terms.
    cross = (i != j) & (row % 3 != 0) & (col % 3 != 0)
    count = jac.shape[0] // 3
    k = np.maximum(i[cross], j[cross])
    strength = np.bincount(k, weights=abs(coo.data[cross]), minlength=count)
    return 2 + int(np.argmin(strength[2 : count - 1]))


def shifted_solution(a, vt, cut):
    """Solve in separate left and right voltage references for one internal volt."""
    # Only the two rows of blocks crossing the cut see a voltage change.
    # At the contacts both ohmic and finite exchange laws are homogeneous
    # in the local coordinates. A common shift leaves all densities and
    # occupations, including dynamic defects, unchanged.
    left = slice(3 * (cut - 1), 3 * cut)
    right = slice(3 * cut, 3 * (cut + 1))
    step = np.array([1.0, -1.0, -1.0]) / vt
    rhs = np.zeros(a.shape[0], dtype=a.dtype)
    rhs[left] = -a[left, right] @ step
    rhs[right] = a[right, left] @ step
    return solve(a, rhs).reshape(-1, 3)
