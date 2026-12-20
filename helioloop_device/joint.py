"""Local thermionic transfer and one charged interface population."""

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from .defects import ChargedSheet, _ratio, _root


class TransferSheet(ChargedSheet):
    """Two separate face activities for each species, sharing one site population."""

    def __init__(self, device, k, charge):
        super().__init__(device, k, charge)
        self.transfer = (device.transfer_n[k], device.transfer_p[k])

    def _branch(self, electron, a, b, h, g, u, v, alpha, weight):
        """Two half cells, a transfer resistance, and a capture path on each side.

        Flux is positive from right to left in particle units. Activity is
        referenced to the left node. The capture laws are affine in activity
        at fixed occupation. Eliminate both face activities before solving
        the single remaining steady-state equation.
        """
        off = 0 if electron else 2
        sign = 1 if electron else -1
        logs = self.ln if electron else self.lp
        pop_l = np.exp(logs[0] + sign * (u + h))
        pop_r = np.exp(logs[1] + sign * (v + h))
        left = self.mobility[off] * _ratio(-sign * a) / (self.vt * pop_l)
        right = self.mobility[off + 1] * _ratio(sign * b) / (self.vt * pop_r)
        if self.sat:
            left *= np.sqrt(1 + (a * self.sat[off]) ** 2)
            right *= np.sqrt(1 + (b * self.sat[off + 1]) ** 2)
        barrier = self.transfer[off // 2] * np.exp(-sign * a) / (self.vt * pop_l)
        # Capture at undepleted adjacent activities, using detailed balance
        # to avoid cancellation when the trap and reservoir are aligned.
        dl, dr = self.speeds[off : off + 2] * weight * np.exp(logs + sign * (u + a + h))
        jump = sign * (g - h)
        bl = dl * (-np.expm1(sign * (alpha - h)))
        br = dr * np.exp(jump) * (-np.expm1(sign * (alpha - g)))
        xl, xr = 1 + left * dl, 1 + right * dr
        flow = (np.expm1(jump) + left * bl / xl - right * br / xr) / (
            barrier + left / xl + right / xr
        )
        cl = (bl + dl * left * flow) / xl
        cr = (br - dr * right * flow) / xr
        return flow, cl, cr

    def _flux(self, y, alpha, f, empty):
        (u, fn, fp), (v, gn, gp) = y
        charge = empty if self.donor else -f
        a = (v - u) * self.w + self.fixed + self.strength * charge
        b = v - u - a
        jn, nl, nr = self._branch(True, a, b, fn, gn, u, v, alpha, empty)
        jp, pl, pr = self._branch(False, a, b, fp, gp, u, v, alpha, f)
        sheet = self.density * charge
        # Residual of each adjacent cell before sharing a DC pair sink.
        residual = np.array(
            [(1 - self.w) * sheet, jn - nl, -jp + pl, self.w * sheet, -jn - nr, jp + pr]
        )
        return nl + nr, pl + pr, residual

    def _base(self, y):
        return (1 - self.w) * y[0, 0] + self.w * y[1, 0] + self.fixed - self.et

    def _population(self, y, alpha):
        x = self._base(y) + alpha
        shift = _root(self.donor, self.strength, lambda z: expit(x.real + z))
        t = x.real + shift
        f, empty = expit(t), expit(-t)
        if np.iscomplexobj(x):
            df = 1j * x.imag * f * empty / (1 + self.strength * f * empty)
            return f + df, empty - df
        return f, empty

    def _static(self, y, alpha):
        f, empty = self._population(y, alpha)
        sn, sp, r = self._flux(y, alpha, f, empty)
        return sn - sp, f, sn, r

    def _level(self, y):
        # The trap chemical potential is bounded by the driving reservoirs.
        lo, hi = np.min(y.real[:, 1:]), np.max(y.real[:, 1:])
        if lo == hi:
            return lo
        lo_val = self._static(y.real, lo)[0]
        hi_val = self._static(y.real, hi)[0]
        if lo_val < 0 or hi_val > 0:
            raise ArithmeticError("Interface site balance lost its reservoir bracket")
        return brentq(lambda value: self._static(y.real, value)[0], lo, hi, xtol=1e-14)

    def solve(self, y):
        """Shared DC pair sink plus currents consistent with its volume split."""
        alpha = self._level(y)
        if np.iscomplexobj(y):
            derivative = self._static(y.real, alpha + 1e-25j)[0].imag / 1e-25
            if not np.isfinite(derivative) or derivative >= 0:
                raise ArithmeticError("Degenerate interface rate")
            alpha -= 1j * self._static(y, alpha)[0].imag / derivative
        _, f, sink, r = self._static(y, alpha)
        wl = (1 - self.w) * sink
        return f, sink, self.w, self.w, r[1] + wl, r[2] - wl

    def _kinetics(self, y, t):
        # Use log(f/(1-f)) to retain the empty population near saturation.
        f, empty = expit(t.real), expit(-t.real)
        slope = f * empty
        if slope == 0:
            raise ValueError("Interface occupation is numerically saturated")
        if np.iscomplexobj(t):
            f += 1j * t.imag * slope
            empty -= 1j * t.imag * slope
        charge = empty if self.donor else -f
        alpha = t - self._base(y) - self.strength * charge
        sn, sp, r = self._flux(y, alpha, f, empty)
        # The static numerator vanishes. Only its derivative contributes
        # to the linearization, so divide by the unperturbed slope.
        return (sn - sp) / (self.density * slope), r

    def linearize(self, variables, q):
        y = variables.reshape(-1, 3)[self.i : self.i + 2]
        alpha = self._level(y)
        f, empty = self._population(y, alpha)
        t = self._base(y) + alpha + self.strength * (empty if self.donor else -f)
        return self._eliminate(y, q, t)
