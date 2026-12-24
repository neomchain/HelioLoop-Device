"""Cell-centred finite volumes, thermal-voltage variables and sparse Newton solves."""

import warnings
from dataclasses import dataclass, replace

import numpy as np
from scipy.constants import Boltzmann, c, electron_mass, epsilon_0, h
from scipy.constants import elementary_charge as Q
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import MatrixRankWarning, spsolve

from .defects import Center, ChargedSheet
from .joint import TransferSheet

EPS = epsilon_0 / 100  # F/cm
HC = h * c * 1e9  # J nm


def _face_level(weight, rest, x):
    """log(rest + weight * exp(x)) where rest + weight = 1, complex-step safe.

    log1p(weight * expm1(x)) is kept where it is accurate (it is exactly 0 at
    equilibrium). At a large band offset weight rounds to 1 while x << 0, and
    that form becomes log(0); there the two terms are summed as logarithms.
    """
    term = weight * np.expm1(np.where(x.real < 30, x, 0))
    direct = (x.real < 30) & (term.real > -0.5)
    u, v = np.log(rest), np.log(weight) + x
    high = np.where(u.real >= v.real, u, v)
    low = np.where(u.real >= v.real, v, u)
    summed = high + np.log1p(np.exp(low - high))
    return np.where(direct, np.log1p(np.where(direct, term, 0)), summed)


class ConvergenceError(RuntimeError):
    pass


def exprel(z):
    """expm1(z)/z with a removable singularity, including complex perturbations."""
    small = abs(z) < 1e-4
    out = np.empty_like(z)
    s = z[small]
    out[small] = 1 + s * (0.5 + s * (1 / 6 + s / 24))
    out[~small] = np.expm1(z[~small]) / z[~small]
    return out


@dataclass
class State:
    internal_v: float
    light: float
    variables: np.ndarray
    iterations: int
    owner: object


class Device:
    def __init__(self, project):
        self.project = project
        self._identity = object()
        self.vt = (
            Boltzmann * project.temperature / Q
            if project.statistics_convention == "si"
            else 0.0259 * (project.temperature / 300.0)
        )
        if project.barriers:
            from .tunneling import transport

            project = transport(project, self.vt)
        self.exchange = project
        self.reference = project.layers[0].chi + project.layers[0].eg / 2
        cells, owners, dop, fractions = [], [], [], []
        self._layer_edges = []
        self._site_scales = {}
        for i, layer in enumerate(project.layers):
            t = np.linspace(-1, 1, project.cells_per_layer + 1)
            k = project.mesh_grading
            f = (1 + (np.tanh(k * t) / np.tanh(k) if k else t)) / 2
            if project.mesh_fractions:
                f = np.asarray(project.mesh_fractions[i])
            self._layer_edges.append(f)
            cells.extend(np.diff(f) * layer.width_um * 1e-4)
            owners.extend([i] * (len(f) - 1))
            fractions.extend((f[1:] + f[:-1]) / 2)
            end = layer.doping if layer.doping_end is None else layer.doping_end
            dop.extend(layer.doping + (end - layer.doping) * (f[1:] + f[:-1]) / 2)
        self.width = np.r_[0.0, cells, 0.0]
        self.owner = np.r_[owners[0], owners, owners[-1]]
        net = np.r_[project.layers[0].doping, dop, end]
        self.donors, self.acceptors = np.maximum(net, 0), np.maximum(-net, 0)
        self.trap_scale = np.ones_like(self.width)
        fractions = np.r_[0.0, fractions, 1.0]
        self.x = np.cumsum(self.width) - self.width / 2
        self.dx = np.diff(self.x)
        self.count = len(self.x)
        for key in (
            "eg",
            "chi",
            "eps",
            "nc",
            "nv",
            "mu_n",
            "mu_p",
            "vsat_n",
            "vsat_p",
            "alpha",
            "radiative",
            "auger_n",
            "auger_p",
        ):
            setattr(
                self,
                key,
                np.array([getattr(l, key) for l in project.layers], dtype=float)[
                    self.owner
                ],
            )
        for i, layer in enumerate(project.layers):
            for profile in layer.profiles:
                mask = self.owner == i
                getattr(self, profile.parameter)[mask] = profile.at(fractions[mask])
        self.doping = self.donors - self.acceptors
        thermal = np.sqrt(
            project.temperature / (project.reference_temperature or project.temperature)
        )
        self.nc *= thermal**3
        self.nv *= thermal**3
        # Relative permittivity is piecewise constant within each half-cell.
        dl, dr = self.width[:-1] / 2, self.width[1:] / 2
        resistance = dl / self.eps[:-1] + dr / self.eps[1:]
        self.dleft = (dl / self.eps[:-1]) / resistance
        self.flux_factor = EPS * self.vt / resistance
        self.rn_l = dl / self.mu_n[:-1]
        self.rn_r = dr / self.mu_n[1:]
        self.rp_l = dl / self.mu_p[:-1]
        self.rp_r = dr / self.mu_p[1:]
        self.saturation = bool(self.vsat_n.any() or self.vsat_p.any())
        if self.saturation:
            # |mu E / vsat| on each half cell equals this factor times |Δu|.
            def factor(r, vsat):
                return np.divide(
                    self.vt, r * vsat, out=np.zeros_like(r), where=r * vsat > 0
                )

            self.sat_nl = factor(self.rn_l, self.vsat_n[:-1])
            self.sat_nr = factor(self.rn_r, self.vsat_n[1:])
            self.sat_pl = factor(self.rp_l, self.vsat_p[:-1])
            self.sat_pr = factor(self.rp_r, self.vsat_p[1:])
        self.ln0 = np.log(self.nc) + (self.chi - self.reference) / self.vt
        self.lp0 = np.log(self.nv) + (self.reference - self.chi - self.eg) / self.vt
        self.ni = np.exp((self.ln0 + self.lp0) / 2)
        self.neutral = (self.lp0 - self.ln0) / 2 + np.arcsinh(
            self.doping / (2 * self.ni)
        )
        self.traps = []
        # Nonthermal emission rates are populated only inside the DC optical
        # defect experiment, after the unilluminated contact solve.
        self._photo_rates = {}
        self.trap_groups = []
        self.multivalent = []
        for i, layer in enumerate(project.layers):
            mask = self.owner == i
            self.multivalent.extend(
                Center(self, mask, index, trap, thermal)
                for index, trap in enumerate(layer.multivalent, 1)
            )
            for index, group in enumerate(layer.traps, 1):
                if group.capture_table or group.distribution != "single":
                    # A low-order quadrature can miss an out-of-gap end of a tail.
                    lo, hi = group.energy_bounds
                    intrinsic = self.vt * np.log(self.nv[mask] / self.ni[mask])
                    tol = 8 * np.spacing(self.eg[mask])
                    if np.any(
                        (intrinsic + lo < -tol) | (intrinsic + hi > self.eg[mask] + tol)
                    ):
                        raise ValueError(
                            f"Trap distribution outside the gap of {layer.name}"
                        )
                for weight, t in group.levels():
                    if thermal != 1:
                        t = replace(t, tau_n=t.tau_n / thermal, tau_p=t.tau_p / thermal)
                    self.traps.append((mask, t))
                    self.trap_groups.append((index, weight))
        self.charged = [(mask, t) for mask, t in self.traps if t.density]
        if self.charged or self.multivalent:
            for _ in range(160):
                n, p = np.exp(self.ln0 + self.neutral), np.exp(self.lp0 - self.neutral)
                trap_charge, derivative = self.trap_charge(n, p, equilibrium=True)
                delta = (p - n + self.doping + trap_charge) / (n + p - derivative)
                self.neutral += np.clip(delta, -2.0, 2.0)
                if np.max(abs(delta)) < 1e-11:
                    break
            else:
                raise ConvergenceError("Contact neutrality solve failed")
        for side, work_function in (
            (0, project.left_work_function),
            (-1, project.right_work_function),
        ):
            if work_function is not None:
                self.neutral[side] = (self.reference - work_function) / self.vt
        self.sheet = np.zeros(self.count)
        self.faces = faces = np.flatnonzero(np.diff(self.owner))
        self.fixed_charge = np.zeros(self.count)
        if project.sheet_charge:
            # Eliminate the dielectric interface potential exactly, including its sheet source.
            w = self.dleft[faces]
            ns = np.asarray(project.sheet_charge)
            self.fixed_charge[faces] += (1 - w) * ns / self.width[faces]
            self.fixed_charge[faces + 1] += w * ns / self.width[faces + 1]
            self.face_shift = Q * ns * w * (1 - w) / self.flux_factor[faces]
        if project.thermionic or project.richardson_masses:
            i, j = faces, faces + 1
            if project.richardson_masses:
                # Richardson number flux per cm² at the higher barrier.
                flux = (
                    4
                    * np.pi
                    * electron_mass
                    * (Boltzmann * project.temperature) ** 2
                    / (1e4 * h**3)
                )
                mn, mp = np.asarray(project.richardson_masses).T
                sn = flux * mn / np.minimum(self.nc[i], self.nc[j])
                sp = flux * mp / np.minimum(self.nv[i], self.nv[j])
            else:
                sn, sp = thermal * np.asarray(project.thermionic).T
            # Face densities per unit left activity, evaluated at the higher
            # conduction edge and lower valence edge using common emission DOS.
            cn = np.minimum(self.nc[i], self.nc[j]) / self.nc[i]
            cp = np.minimum(self.nv[i], self.nv[j]) / self.nv[i]
            bn = np.maximum(self.chi[i] - self.chi[j], 0)
            bp = np.maximum(self.chi[j] + self.eg[j] - self.chi[i] - self.eg[i], 0)
            self.transfer_n = (self.vt / (sn * cn)) * np.exp(bn / self.vt)
            self.transfer_p = (self.vt / (sp * cp)) * np.exp(bp / self.vt)
        if project.interface_traps:
            self.capture = np.array(
                [
                    [t.sn_left, t.sn_right, t.sp_left, t.sp_right, t.above_ev]
                    for t in project.interface_traps
                ],
                dtype=float,
            ).T
            self.capture[:4] *= thermal
            snl, snr, spl, spr, level = self.capture
            ev = -self.chi - self.eg
            et = np.maximum(ev[faces], ev[faces + 1]) + level
            self.emission_p = sum(
                sp * self.nv[j] * np.exp((ev[j] - et) / self.vt)
                for j, sp in ((faces, spl), (faces + 1, spr))
            )
            self.emission = sum(
                sn * self.nc[j] * np.exp((et + self.chi[j]) / self.vt)
                + sp * self.nv[j] * np.exp((ev[j] - et) / self.vt)
                for j, sn, sp in ((faces, snl, spl), (faces + 1, snr, spr))
            )
        elif project.interface_s:
            self.sheet[faces + 1] = (
                np.asarray(project.interface_s) * thermal / self.width[faces + 1]
            )
        sheet_type = (
            TransferSheet
            if project.thermionic or project.richardson_masses
            else ChargedSheet
        )
        self.charged_interfaces = [
            sheet_type(self, k, Q)
            for k, trap in enumerate(project.interface_traps)
            if trap.density
        ]
        self.generation, self.incident = self.optics(project.spectrum)
        if project.opposite_spectrum:
            from .optics import trace

            extra = trace(self, opposite=True)
            self.generation += extra.generation
            self.incident += extra.incident
        if project.generation_profile:
            depth, generation = np.asarray(project.generation_profile).T
            faces = np.r_[0.0, np.cumsum(self.width[1:-1]) * 1e4]
            knots = np.union1d(faces, depth)
            values = np.interp(knots, depth, generation)
            cumulative = np.r_[
                0.0, np.cumsum(np.diff(knots) * (values[1:] + values[:-1]) / 2)
            ]
            self.generation[1:-1] = np.diff(
                np.interp(faces, knots, cumulative)
            ) / np.diff(faces)
            self.incident = project.profile_incident_power or 0.0
        self._jac_indices = []
        n = self.count * 3
        for color in range(9):
            columns = np.arange(color, n, 9)
            cc = np.repeat(columns, 9)
            rr = np.repeat((columns // 3 - 1) * 3, 9) + np.tile(
                np.arange(9), len(columns)
            )
            keep = (rr >= 0) & (rr < n)
            self._jac_indices.append((columns, rr[keep], cc[keep]))

    def optics(self, spectrum):
        """Pair generation per volume and incident irradiance, including optical passes."""
        from .optics import trace

        result = trace(self, spectrum)
        return result.generation, result.incident

    def site_scale(self, trap, sites):
        """Cell mean of this species' depth profile times the layer multiplier."""
        if trap is None or not trap.density_profile:
            return self.trap_scale[sites]
        profile = trap.density_profile
        if profile not in self._site_scales:
            x, scale = np.asarray(profile).T
            out = np.empty_like(self.width)
            out[0], out[-1] = scale[0], scale[-1]
            for i, edges in enumerate(self._layer_edges):
                knots = np.union1d(edges, x)
                y = np.interp(knots, x, scale)
                area = np.diff(knots) * (y[1:] + y[:-1]) / 2
                integral = np.add.reduceat(area, np.searchsorted(knots, edges[:-1]))
                out[(self.owner == i) & (self.width > 0)] = integral / np.diff(edges)
            self._site_scales[profile] = out * self.trap_scale
        return self._site_scales[profile][sites]

    def trap_charge(self, n, p, equilibrium=False):
        charge = np.zeros_like(n)
        derivative = np.zeros_like(n) if equilibrium else None
        for mask, t in self.charged:
            a = self.ni[mask] * np.exp(t.offset_ev / self.vt)
            b = self.ni[mask] * np.exp(-t.offset_ev / self.vt)
            if id(t) in self._photo_rates:
                en, ep = self._photo_rates[id(t)]
                a = a + en * t.tau_n * t.density
                b = b + ep * t.tau_p * t.density
            den = (n[mask] + a) / t.tau_n + (p[mask] + b) / t.tau_p
            occupied = (n[mask] / t.tau_n + b / t.tau_p) / den
            density = t.density * self.site_scale(t, mask)
            charge[mask] += density * (float(t.charge == "donor") - occupied)
            if equilibrium:
                derivative[mask] -= density * occupied * (1 - occupied)
        for center in self.multivalent:
            if equilibrium:
                z, dz = center.equilibrium(n, p)
                derivative[center.mask] += dz
            else:
                z, _ = center.evaluate(n, p)
            charge[center.mask] += z
        return charge, derivative

    def fields(self, y, components=None):
        u, fn, fp = y.reshape(-1, 3).T
        n = np.exp(self.ln0 + u + fn)
        p = np.exp(self.lp0 - u - fp)
        # Integrate inverse drift conductance separately in the two half cells.
        du = np.diff(u)
        a = du * self.dleft
        b = du * (1 - self.dleft)
        if self.project.sheet_charge:
            a[self.faces] += self.face_shift
            b[self.faces] -= self.face_shift
        df, dh = np.diff(fn), np.diff(fp)
        rn_l = self.rn_l * exprel(-a) / n[:-1]
        rn_r = self.rn_r * exprel(b) * np.exp(df) / n[1:]
        rp_l = self.rp_l * exprel(a) / p[:-1]
        rp_r = self.rp_r * exprel(-b) * np.exp(-dh) / p[1:]
        if self.saturation:
            # Analytic in complex perturbations for the sparse Jacobian.
            rn_l *= np.sqrt(1 + (a * self.sat_nl) ** 2)
            rn_r *= np.sqrt(1 + (b * self.sat_nr) ** 2)
            rp_l *= np.sqrt(1 + (a * self.sat_pl) ** 2)
            rp_r *= np.sqrt(1 + (b * self.sat_pr) ** 2)
        rn, rp = rn_l + rn_r, rp_l + rp_r
        if self.exchange.thermionic or self.exchange.richardson_masses:
            i = self.faces
            rn[i] += self.transfer_n * np.exp(-a[i]) / n[i]
            rp[i] += self.transfer_p * np.exp(a[i]) / p[i]
        jn = Q * self.vt * np.expm1(df) / rn
        jp = -Q * self.vt * np.expm1(-dh) / rp
        excess = self.ni**2 * np.expm1(fn - fp)
        auger = self.auger_n * n + self.auger_p * p
        interface = self.sheet / (n + p + 2 * self.ni)
        srh = np.zeros_like(n)
        photo = np.zeros_like(n)
        for k, (mask, trap) in enumerate(self.traps):
            shift = np.exp(trap.offset_ev / self.vt)
            n1, p1 = self.ni[mask] * shift, self.ni[mask] / shift
            if id(trap) in self._photo_rates:
                en, ep = self._photo_rates[id(trap)]
                dn, dp = en * trap.tau_n * trap.density, ep * trap.tau_p * trap.density
                offset = dn * p1 + dp * n1 + dn * dp
                n1, p1 = n1 + dn, p1 + dp
            den = trap.tau_p * (n[mask] + n1) + trap.tau_n * (p[mask] + p1)
            scale = self.site_scale(trap, mask)
            srh[mask] += scale / den
            if id(trap) in self._photo_rates:
                photo[mask] += scale * offset / den
            if components is not None:
                index, weight = self.trap_groups[k]
                if trap.density:
                    density_key = f"trap_{index}_density_cm3"
                    if density_key not in components:
                        components[density_key] = np.zeros_like(n)
                    components[density_key][mask] += scale * trap.density
                key = f"trap_{index}_occupation"
                if key not in components:
                    components[key] = np.zeros_like(n)
                components[key][mask] += (
                    weight * (trap.tau_p * n[mask] + trap.tau_n * p1) / den
                )
        for center in self.multivalent:
            _, coefficient = center.evaluate(n, p, components)
            srh[center.mask] += coefficient
        interface = excess * interface
        if self.project.interface_traps:
            # Interpolate the carrier activities at the common face using the
            # same half-cell drift resistances as the transport flux above.
            i = self.faces
            r = i + 1
            wn = rn_l[i] / rn[i]
            wp = rp_l[i] / rp[i]
            # The other resistances give 1 - w without rounding it to 0.
            exchange = self.exchange.thermionic or self.exchange.richardson_masses
            rest_n = rn[i] - rn_l[i] if exchange else rn_r[i]
            rest_p = rp[i] - rp_l[i] if exchange else rp_r[i]
            fn_face = fn[i] + _face_level(wn, rest_n / rn[i], df[i])
            fp_face = fp[i] - _face_level(wp, rest_p / rp[i], -dh[i])
            snl, snr, spl, spr, _ = self.capture
            electrons = snl * n[i] * np.exp(a[i] + fn_face - fn[i]) + snr * n[
                r
            ] * np.exp(-b[i] + fn_face - fn[r])
            holes = spl * p[i] * np.exp(-a[i] + fp[i] - fp_face) + spr * p[r] * np.exp(
                b[i] + fp[r] - fp_face
            )
            # Shared trap occupancy. Use expm1 for exact equilibrium balance.
            sheet = (
                electrons
                * holes
                * -np.expm1(fp_face - fn_face)
                / (electrons + holes + self.emission)
            )
            if components is not None:
                occupation = (electrons + self.emission_p) / (
                    electrons + holes + self.emission
                )
                interface_charge = np.zeros_like(n)
            for trap in self.charged_interfaces:
                left, k = trap.i, trap.k
                local = y.reshape(-1, 3)[left : left + 2]
                if isinstance(trap, TransferSheet):
                    f, sheet[k], wn[k], wp[k], jn_face, jp_face = trap.solve(local)
                    jn[left], jp[left] = Q * jn_face, Q * jp_face
                else:
                    f, sheet[k], wn[k], wp[k], rn_face, rp_face = trap.solve(local)
                    jn[left] = Q * self.vt * np.expm1(df[left]) / rn_face
                    jp[left] = -Q * self.vt * np.expm1(-dh[left]) / rp_face
                if components is not None:
                    occupation[k] = f
                    ns = trap.density * (trap.donor - f)
                    interface_charge[left] += (1 - trap.w) * ns / self.width[left]
                    interface_charge[left + 1] += trap.w * ns / self.width[left + 1]
            if components is not None:
                f_profile = np.zeros_like(n)
                f_profile[r] = occupation
                components.update(
                    interface_occupation=f_profile,
                    interface_charge_cm3=interface_charge,
                )
            # Split the sink by electron resistance. The face correction gives
            # holes their own split (1-wp, wp) without losing a pair or charge.
            interface[i] += (1 - wn) * sheet / self.width[i]
            interface[r] += wn * sheet / self.width[r]
            jp[i] += Q * (wn - wp) * sheet
        rec = excess * (self.radiative + auger + srh) + interface
        if self._photo_rates:
            rec -= photo
            if components is not None:
                components["photoionization_cm3_s"] = photo
        if components is not None:
            components.update(
                srh_cm3_s=srh * excess,
                radiative_cm3_s=self.radiative * excess,
                auger_cm3_s=auger * excess,
                interface_cm3_s=interface,
            )
        return n, p, jn, jp, rec

    def residual(self, y, v, gen):
        u, fn, fp = y.reshape(-1, 3).T
        details = {} if self.charged_interfaces else None
        n, p, jn, jp, rec = self.fields(y, details)
        source = Q * self.width * (rec - gen)
        charge = p - n + self.doping + self.fixed_charge
        if details is not None:
            charge += details["interface_charge_cm3"]
        if self.charged or self.multivalent:
            charge += self.trap_charge(n, p)[0]
        out = np.empty((self.count, 3), dtype=y.dtype)
        out[1:-1, 0] = (
            np.diff(self.flux_factor * np.diff(u)) + Q * self.width[1:-1] * charge[1:-1]
        )
        out[1:-1, 1] = np.diff(jn) - source[1:-1]
        out[1:-1, 2] = np.diff(jp) + source[1:-1]
        out[0] = (u[0] - self.neutral[0], fn[0], fp[0])
        bias = v / self.vt
        out[-1] = (u[-1] - self.neutral[-1] - bias, fn[-1] + bias, fp[-1] + bias)
        for side, speeds in (
            (0, self.exchange.left_contact),
            (-1, self.exchange.right_contact),
        ):
            edge_sign = 1 if side == 0 else -1
            if speeds[0] is not None:
                neq = np.exp(self.ln0[side] + self.neutral[side])
                out[side, 1] = jn[side] - edge_sign * Q * speeds[0] * neq * np.expm1(
                    u[side] - self.neutral[side] + fn[side]
                )
            if speeds[1] is not None:
                peq = np.exp(self.lp0[side] - self.neutral[side])
                out[side, 2] = jp[side] + edge_sign * Q * speeds[1] * peq * np.expm1(
                    self.neutral[side] - u[side] - fp[side]
                )
        return out.ravel()

    def jacobian(self, y, v, gen):
        values, rows, cols = [], [], []
        for columns, rr, cc in self._jac_indices:
            perturbed = y.astype(complex)
            perturbed[columns] += 1e-25j
            deriv = self.residual(perturbed, v, gen).imag / 1e-25
            values.append(deriv[rr])
            rows.append(rr)
            cols.append(cc)
        return coo_matrix(
            (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
            shape=(len(y), len(y)),
        ).tocsc()

    def _gummel(self, v, gen, initial):
        """Nonlinear block Gauss–Seidel in potential and the two quasi-Fermi levels."""
        y = initial.copy()
        for iteration in range(self.project.max_iterations):
            change = 0.0
            for field in range(3):
                idx = np.arange(field, len(y), 3)
                jac = self.jacobian(y, v, gen)[idx, :][:, idx]
                residual = self.residual(y, v, gen)[idx]
                scale = np.asarray(abs(jac).sum(axis=1)).ravel()
                with warnings.catch_warnings():
                    warnings.simplefilter("error", MatrixRankWarning)
                    try:
                        delta = spsolve(diags(1 / scale) @ jac, -residual / scale)
                    except (MatrixRankWarning, RuntimeError) as exc:
                        raise ConvergenceError("Gummel block singular") from exc
                largest = np.max(abs(delta))
                if not np.isfinite(largest):
                    raise ConvergenceError("Nonfinite Gummel update")
                change = max(change, largest)
                y[idx] += delta * min(1.0, 2.0 / max(largest, 1e-30))
            if change < self.project.tolerance:
                return y, iteration + 1
        raise ConvergenceError(f"Gummel iteration limit at {v:g} V")

    def _solve(self, v, gen, initial):
        if self.project.method == "gummel":
            return self._gummel(v, gen, initial)
        y = initial.copy()
        for step in range(self.project.max_iterations):
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                f = self.residual(y, v, gen)
                jac = self.jacobian(y, v, gen)
            scale = np.asarray(abs(jac).sum(axis=1)).ravel()
            if not np.all(np.isfinite(scale)) or np.min(scale) <= 0:
                raise ConvergenceError(f"Singular or nonfinite Jacobian at {v:g} V")
            with warnings.catch_warnings():
                warnings.simplefilter("error", MatrixRankWarning)
                try:
                    delta = spsolve(diags(1 / scale) @ jac, -f / scale)
                except (MatrixRankWarning, RuntimeError) as e:
                    raise ConvergenceError(f"Linear solve failed at {v:g} V") from e
            size = np.max(abs(delta))
            if not np.isfinite(size):
                raise ConvergenceError(f"Nonfinite Newton step at {v:g} V")
            if (
                size < self.project.tolerance
                and np.max(abs(f / scale)) < self.project.tolerance
            ):
                return y, step
            # Large quasi-Fermi corrections occur when illuminating a dark minority
            # population. Bound individual field updates, then test a new residual.
            direction = delta * min(1.0, 3.0 / max(size, 1e-30))
            norm = np.linalg.norm(f / scale)
            for factor in 0.5 ** np.arange(14):
                candidate = y + factor * direction
                with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                    score = np.linalg.norm(self.residual(candidate, v, gen) / scale)
                if score < norm:
                    y = candidate
                    break
            else:
                raise ConvergenceError(
                    f"Newton line search stalled at {v:g} V (step {step})"
                )
        raise ConvergenceError(f"Newton iteration limit at {v:g} V")

    def equilibrium(self):
        y = np.zeros((self.count, 3))
        y[:, 0] = self.neutral
        u = y[:, 0]
        from scipy.sparse import diags as bands

        for _ in range(150):
            n, p = np.exp(self.ln0 + u), np.exp(self.lp0 - u)
            charge, dcharge = self.trap_charge(n, p, equilibrium=True)
            f = (
                np.diff(self.flux_factor * np.diff(u))
                + Q
                * self.width[1:-1]
                * (p - n + self.doping + charge + self.fixed_charge)[1:-1]
            )
            main = -(
                self.flux_factor[1:]
                + self.flux_factor[:-1]
                + Q * self.width[1:-1] * (n + p - dcharge)[1:-1]
            )
            off = self.flux_factor[1:-1]
            if self.charged_interfaces:
                off = off.copy()
                for trap in self.charged_interfaces:
                    ns, slope = trap.equilibrium(u)
                    j = trap.i - 1
                    weights = np.array([1 - trap.w, trap.w])
                    f[j : j + 2] += Q * ns * weights
                    main[j : j + 2] += Q * slope * weights**2
                    off[j] += Q * slope * np.prod(weights)
            du = spsolve(bands([off, main, off], [-1, 0, 1], format="csc"), -f)
            u[1:-1] += np.clip(du, -2.0, 2.0)
            if np.max(abs(du)) < 1e-10:
                return State(0.0, 0.0, y.ravel(), _ + 1, self._identity)
        raise ConvergenceError("Equilibrium Poisson iteration limit")

    def solve(self, voltage=0.0, light=1.0, previous=None):
        if not np.isfinite(voltage) or not np.isfinite(light) or light < 0:
            raise ValueError(
                "Bias and light scale must be finite; light must be nonnegative"
            )
        state = previous if previous is not None else self.equilibrium()
        if state.owner is not self._identity or state.variables.shape != (
            3 * self.count,
        ):
            raise ValueError("Incompatible initial state")
        steps = 0
        # Increase optical power geometrically to populate dark minority bands.
        if state.light != light:
            powers = [light]
            if state.light < light and np.any(self.generation):
                powers = list(np.geomspace(max(light * 1e-12, state.light), light, 10))
            for power in powers:
                y, it = self._solve(
                    state.internal_v, power * self.generation, state.variables
                )
                steps += it
                state = State(state.internal_v, power, y, steps, self._identity)
        dv = voltage - state.internal_v
        if dv:
            count = max(1, int(np.ceil(abs(dv) / 0.06)))
            for v in np.linspace(state.internal_v, voltage, count + 1)[1:]:
                y, it = self._solve(v, light * self.generation, state.variables)
                steps += it
                state = State(float(v), light, y, steps, self._identity)
        return state

    def currents(self, state):
        if state.owner is not self._identity:
            raise ValueError("State belongs to another device")
        _, _, jn, jp, _ = self.fields(state.variables)
        return -(jn + jp) + self.project.shunt_conductance * state.internal_v

    def current_precision(self, state):
        """Compare three DC current evaluations in A/cm² at fixed internal bias.

        For a converged steady state, compute one further Newton step. On
        very conductive faces adding that step to stored quasi-Fermi levels
        can lose the entire change in a small voltage drop. Also propagate
        the step directly through the face laws as a directional derivative.
        This is an optional first-order diagnostic. It never changes the
        state, default terminal current, or convergence decision.
        """
        raw = self.currents(state)
        y = state.variables
        args = (state.internal_v, self.generation * state.light)
        residual = self.residual(y, *args)
        jac = self.jacobian(y, *args)
        scale = np.asarray(abs(jac).sum(axis=1)).ravel()
        if not np.isfinite(scale).all() or np.any(scale <= 0):
            raise ConvergenceError("Singular DC derivative")
        with warnings.catch_warnings():
            warnings.simplefilter("error", MatrixRankWarning)
            try:
                delta = spsolve(diags(1 / scale) @ jac, -residual / scale)
            except (MatrixRankWarning, RuntimeError) as exc:
                raise ConvergenceError("DC precision solve failed") from exc
        size = float(np.max(abs(delta)))
        if (
            not np.isfinite(size)
            or max(size, np.max(abs(residual / scale))) >= self.project.tolerance
        ):
            raise ConvergenceError("A converged steady state is required")
        eps = 1e-20
        _, _, dn, dp, _ = self.fields(y.astype(complex) + 1j * eps * delta)
        refined = raw - (dn.imag + dp.imag) / eps
        rounded = self.currents(replace(state, variables=y + delta))
        remaining = float(np.max(abs((residual + jac @ delta) / scale)))
        if not all(np.isfinite(x).all() for x in (raw, rounded, refined, remaining)):
            raise ConvergenceError("Nonfinite DC precision estimate")
        return {
            "raw_A_cm2": raw,
            "rounded_A_cm2": rounded,
            "linearized_A_cm2": refined,
            "step_thermal": size,
            "scaled_linear_residual": remaining,
        }

    def terminal(self, state):
        current = float(np.mean(self.currents(state)))
        return state.internal_v + self.project.series * current, current

    def profile(self, state):
        if state.owner is not self._identity:
            raise ValueError("State belongs to another device")
        y = state.variables
        u, fn, fp = y.reshape(-1, 3).T
        detail = {}
        n, p, jn, jp, rec = self.fields(y, detail)
        ec = self.reference - self.chi - self.vt * u
        return (
            dict(
                x_um=self.x * 1e4,
                potential_V=u * self.vt,
                Ec_eV=ec,
                Ev_eV=ec - self.eg,
                Efn_eV=fn * self.vt,
                Efp_eV=fp * self.vt,
                n_cm3=n,
                p_cm3=p,
                generation_cm3_s=self.generation * state.light,
                recombination_cm3_s=rec,
                donors_cm3=self.donors.copy(),
                acceptors_cm3=self.acceptors.copy(),
                trap_charge_cm3=self.trap_charge(n, p)[0],
                fixed_charge_cm3=self.fixed_charge.copy(),
                **detail,
            ),
            {
                # The field is the average between adjacent nodes. Currents
                # live at the common volume face, including both contacts.
                "x_um": np.cumsum(self.width[:-1]) * 1e4,
                "field_V_cm": -self.vt * np.diff(u) / self.dx,
                "Jn_A_cm2": jn,
                "Jp_A_cm2": jp,
            },
        )
