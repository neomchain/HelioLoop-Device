"""Eliminate coupled charge states locally, preserving nearest-neighbor sparsity."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.special import expit


@dataclass
class Relaxation:
    """One block per volume in the independent cumulative occupation coordinates."""

    operator: np.ndarray
    static: np.ndarray
    slopes: np.ndarray
    sites: np.ndarray

    def correction(self, omega, shape):
        # (A + iωI)⁻¹ A δF_static − δF_static, evaluated without cancellation.
        shifts = 1j * omega
        dynamic_delta = np.linalg.solve(
            self.operator + shifts * np.eye(self.operator.shape[-1]),
            -shifts * self.static,
        )
        block = self.slopes @ dynamic_delta
        indices = 3 * self.sites[:, None] + np.arange(3)
        return coo_matrix(
            (
                block.ravel(),
                (
                    np.repeat(indices, 3, axis=1).ravel(),
                    np.tile(indices, (1, 3)).ravel(),
                ),
            ),
            shape=shape,
        ).tocsc()


class Center:
    """Sequential one-electron transitions with a single normalized state vector."""

    def __init__(self, d, mask, index, trap, thermal):
        self.mask = mask
        self.index = index
        self.density = trap.density * d.site_scale(trap, mask)
        self.charge = trap.initial_charge
        offset, cn, cp, g = np.array(
            [
                (t.offset_ev, t.capture_n, t.capture_p, t.degeneracy)
                for t in trap.transitions
            ]
        ).T
        ni = d.ni[mask, None]
        above = d.vt * np.log(d.nv[mask, None] / ni) + offset
        if np.any((above < 0) | (above > d.eg[mask, None])):
            raise ValueError("Multivalent transition outside the local gap")
        self.cn = cn * thermal
        self.cp = cp * thermal
        self.en = self.cn * ni * np.exp(offset / d.vt) / g
        self.ep = self.cp * ni * np.exp(-offset / d.vt) * g
        self.state = np.arange(len(offset) + 1)

    def probabilities(self, n, p):
        add = n[self.mask, None] * self.cn + self.ep
        remove = p[self.mask, None] * self.cp + self.en
        # Shift the log weights before exponentiation. The real shift is a
        # common normalization and cancels even for complex-step derivatives.
        logs = np.cumsum(np.log(add) - np.log(remove), axis=1)
        logs = np.column_stack([np.zeros(len(logs)), logs])
        weights = np.exp(logs - logs.real.max(axis=1, keepdims=True))
        return weights / weights.sum(axis=1, keepdims=True), remove

    def evaluate(self, n, p, details=None):
        weights, remove = self.probabilities(n, p)
        mean = weights @ self.state
        # Net capture equals this coefficient times n*p-ni² for every pair.
        coefficient = self.density * np.sum(
            weights[:, :-1] * self.cn * self.cp / remove, axis=1
        )
        if details is not None:
            key = f"center_{self.index}_density_cm3"
            if key not in details:
                details[key] = np.zeros_like(n)
            details[key][self.mask] = self.density
            for s, probability in enumerate(weights.T):
                key = f"center_{self.index}_state_{s}_occupation"
                if key not in details:
                    details[key] = np.zeros_like(n)
                details[key][self.mask] = probability
        return self.density * (self.charge - mean), coefficient

    def equilibrium(self, n, p):
        weights, _ = self.probabilities(n, p)
        mean = weights @ self.state
        # At equilibrium increasing u by du multiplies each ratio by exp(du).
        variance = np.sum(weights * (self.state - mean[:, None]) ** 2, axis=1)
        return self.density * (self.charge - mean), -self.density * variance

    def linearize(self, n, p, charge_width):
        """dF_j/dt = add_j P_j − remove_j P_{j+1}, F_j = sum(P_{k>j})."""
        weights, remove = self.probabilities(n, p)
        an = n[self.mask, None] * self.cn
        ap = p[self.mask, None] * self.cp
        add = an + self.ep
        size = add.shape[1]
        diag = np.arange(size)
        off = diag[1:]
        matrix = np.zeros((len(add), size, size))
        matrix[:, diag, diag] = add + remove
        matrix[:, off, off - 1] = -add[:, 1:]
        matrix[:, off - 1, off] = -remove[:, :-1]
        dn = an * weights[:, :-1]
        dp = ap * weights[:, 1:]
        drive = np.stack([dn + dp, dn, dp], axis=2)
        # Poisson and separate capture derivatives with respect to F.
        rn = an + self.en
        rn[:, :-1] -= an[:, 1:]
        rn[:, 1:] -= self.en[:, :-1]
        rp = ap + self.ep
        rp[:, 1:] -= ap[:, :-1]
        rp[:, :-1] -= self.ep[:, 1:]
        slopes = np.stack([-np.ones_like(add), rn, rp], axis=1)
        scale = charge_width[self.mask] * self.density
        return Relaxation(
            matrix,
            np.linalg.solve(matrix, drive),
            slopes * scale[:, None, None],
            np.flatnonzero(self.mask),
        )


def _ratio(x):
    """Scalar exprel, preserving infinitesimal complex perturbations."""
    return 1 + x * (0.5 + x * (1 / 6 + x / 24)) if abs(x) < 1e-4 else np.expm1(x) / x


def _root(donor, strength, occupancy):
    """Solve the dimensionless potential jump caused by a single charged sheet."""
    # Grow toward the full charging bound to avoid overflow at high densities.
    direction = 1 if donor else -1

    def residual(x):
        return x - strength * (donor - occupancy(x))

    span = min(1.0, strength)
    while direction * residual(direction * span) < 0 and span < strength:
        span = min(strength, span * 2)
    return brentq(residual, *sorted((0.0, direction * span)), xtol=1e-14)


class ChargedSheet:
    """Scalar dielectric and SRH balance between two adjacent semiconductor volumes."""

    def __init__(self, d, k, charge):
        self.i = i = d.faces[k]
        self.k = k
        self.w = w = d.dleft[i]
        trap = d.project.interface_traps[k]
        self.density = trap.density
        self.donor = float(trap.charge == "donor")
        self.strength = charge * self.density * w * (1 - w) / d.flux_factor[i]
        self.fixed = d.face_shift[k] if d.project.sheet_charge else 0.0
        self.vt = d.vt
        self.speeds = d.capture[:4, k]
        self.ln = d.ln0[i : i + 2]
        self.lp = d.lp0[i : i + 2]
        et = np.max(-d.chi[i : i + 2] - d.eg[i : i + 2]) + trap.above_ev
        if et > np.min(-d.chi[i : i + 2]):
            raise ValueError("Charged interface level outside the common gap")
        self.et = (d.reference + et) / self.vt
        self.en = self.speeds[:2] @ np.exp(self.ln + self.et)
        self.ep = self.speeds[2:] @ np.exp(self.lp - self.et)
        self.mobility = (d.rn_l[i], d.rn_r[i], d.rp_l[i], d.rp_r[i])
        self.sat = (
            (d.sat_nl[i], d.sat_nr[i], d.sat_pl[i], d.sat_pr[i])
            if d.saturation
            else None
        )

    def equilibrium(self, u):
        x = (1 - self.w) * u[self.i] + self.w * u[self.i + 1] + self.fixed - self.et
        shift = _root(self.donor, self.strength, lambda z: expit(x + z))
        f = expit(x + shift)
        slope = f * (1 - f)
        return self.density * (self.donor - f), -self.density * slope / (
            1 + self.strength * slope
        )

    def _transport(self, y, shift):
        """Integrate both half cells, leaving the capture sinks as unknowns."""
        (u, fn, fp), (v, gn, gp) = y
        a = (v - u) * self.w + self.fixed + shift
        b = v - u - a
        nl, nr, pl, pr = self.mobility
        nl *= _ratio(-a) / np.exp(self.ln[0] + u + fn)
        nr *= _ratio(b) / np.exp(self.ln[1] + v + fn)
        pl *= _ratio(a) / np.exp(self.lp[0] - u - fp)
        pr *= _ratio(-b) / np.exp(self.lp[1] - v - fp)
        if self.sat:
            l, r, L, R = self.sat
            nl *= np.sqrt(1 + (a * l) ** 2)
            nr *= np.sqrt(1 + (b * r) ** 2)
            pl *= np.sqrt(1 + (a * L) ** 2)
            pr *= np.sqrt(1 + (b * R) ** 2)
        wn = nl / (nl + nr)
        wp = pl / (pl + pr)
        fn0 = fn + np.log1p(wn * np.expm1(gn - fn))
        fp0 = fp - np.log1p(wp * np.expm1(fp - gp))
        # Capture fluxes before depletion. A sink S reduces them by An*S, Ap*S.
        sn = self.speeds[:2] @ np.exp(self.ln + u + a)
        sp = self.speeds[2:] @ np.exp(self.lp - u - a)
        e = sn * np.exp(fn0)
        h = sp * np.exp(-fp0)
        an = sn * np.exp(fn) * wn * nr / self.vt
        ap = sp * np.exp(-fp) * wp * pr / self.vt
        return e, h, an, ap, wn, wp, nl + nr, pl + pr, fn0, fp0

    def _local(self, y, shift):
        """At steady state both carrier capture fluxes equal the pair sink."""
        e, h, an, ap, wn, wp, rn, rp, fn0, fp0 = self._transport(y, shift)
        c = e * h * (-np.expm1(fp0 - fn0))
        bq = e + h + self.en + self.ep + e * ap + h * an
        aq = an + ap + an * ap
        sink = 2 * c / (bq + np.sqrt(bq * bq - 4 * aq * c))
        e -= an * sink
        h -= ap * sink
        occupation = (e + self.ep) / (e + h + self.en + self.ep)
        return occupation, sink, wn, wp, rn, rp

    def _kinetics(self, y, f):
        """Two distinct net carrier fluxes when the site can store charge."""
        shift = self.strength * (self.donor - f)
        e, h, an, ap, wn, wp, rn, rp, _, _ = self._transport(y, shift)
        sn = ((1 - f) * e - f * self.en) / (1 + (1 - f) * an)
        sp = (f * h - (1 - f) * self.ep) / (1 + f * ap)
        sheet = self.density * (self.donor - f)
        jn = self.vt * np.expm1(y[1, 1] - y[0, 1]) / rn
        jp = -self.vt * np.expm1(y[0, 2] - y[1, 2]) / rp
        # Face contributions to the six neighboring residuals, divided by q.
        contribution = np.array(
            [
                (1 - self.w) * sheet,
                jn - (1 - wn) * sn,
                jp + (1 - wp) * sp,
                self.w * sheet,
                -jn - wn * sn,
                -jp + wp * sp,
            ]
        )
        return (sn - sp) / self.density, contribution

    def linearize(self, variables, q):
        """Eliminate one occupation by the Schur complement at frequency ω."""
        y = variables.reshape(-1, 3)[self.i : self.i + 2]
        return self._eliminate(y, q, self.solve(y)[0])

    def _eliminate(self, y, q, f):
        """Linearize one scalar kinetic coordinate at its steady state."""
        eps = 1e-25
        df, residual = self._kinetics(y, f + 1j * eps)
        rate = -df.imag / eps
        if not np.isfinite(rate) or rate <= 0:
            raise ValueError("Charged interface has no stable relaxation pole")
        slope = q * residual.imag / eps
        drive = np.array(
            [
                self._kinetics(y + 1j * eps * v.reshape(2, 3), f)[0].imag / eps
                for v in np.eye(6)
            ]
        )
        block = np.outer(slope, drive / rate)
        ids = 3 * self.i + np.arange(6)
        return np.array([rate]), block[None], np.repeat(ids, 6), np.tile(ids, 6)

    def solve(self, y):
        # First solve on the real axis, then differentiate the scalar constraint
        # implicitly. Bracketing alone would erase the Jacobian perturbation.
        z = _root(self.donor, self.strength, lambda v: self._local(y.real, v)[0])
        if np.iscomplexobj(y):
            derivative = self._local(y.real, z + 1e-25j)[0].imag / 1e-25
            z -= (
                1j
                * self.strength
                * self._local(y, z)[0].imag
                / (1 + self.strength * derivative)
            )
        return self._local(y, z)
