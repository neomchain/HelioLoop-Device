"""Interpolate simultaneous terminal sweeps on the measured voltage mesh."""

from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class PortInverse:
    voltage: np.ndarray
    covered: np.ndarray
    ambiguous: np.ndarray


class PortMap:
    """Two signed port voltages (V) and currents into the device (A/cm²).

    The voltage inputs are strictly ordered row and column axes. Adjacent
    finite grid cells define a piecewise affine map. Never extrapolate.
    """

    def __init__(self, va, vb, ja, jb, *, diagonal="main"):
        va, vb = np.asarray(va, float), np.asarray(vb, float)
        for axis in (va, vb):
            if (
                axis.ndim != 1
                or len(axis) < 2
                or not np.isfinite(axis).all()
                or not (np.all(np.diff(axis) > 0) or np.all(np.diff(axis) < 0))
            ):
                raise ValueError("Use finite strictly ordered voltage axes")
        j = np.stack([ja, jb], axis=-1).astype(float)
        if j.shape != (len(va), len(vb), 2) or np.isinf(j).any():
            raise ValueError(
                "Current maps must match the axes. Use NaN for a missing sample"
            )
        if va[0] > va[-1]:
            va = va[::-1]
            j = j[::-1, :]
        if vb[0] > vb[-1]:
            vb = vb[::-1]
            j = j[:, ::-1]
        v = np.stack(np.meshgrid(va, vb, indexing="ij"), axis=-1)
        indices = np.arange(v.shape[0] * v.shape[1]).reshape(v.shape[:2])
        flat = indices[:-1, :-1].ravel()
        corners = flat[:, None] + [0, len(vb), len(vb) + 1, 1]
        ok = np.isfinite(j.reshape(-1, 2)[corners]).all(axis=(1, 2))
        if not ok.any() or diagonal not in ("main", "other"):
            raise ValueError("Need a complete cell and main or other diagonal")
        triangles = (
            np.array([[0, 1, 2], [0, 2, 3]])
            if diagonal == "main"
            else np.array([[0, 1, 3], [1, 2, 3]])
        )
        nodes = corners[ok][:, triangles].reshape(-1, 3)
        self.v = v.reshape(-1, 2)[nodes]
        self.j = j.reshape(-1, 2)[nodes]
        self.dv = self.v[:, 1:] - self.v[:, :1]
        self.dj = self.j[:, 1:] - self.j[:, :1]
        # A zero area or numerically singular image has no unique inverse.
        sv = np.linalg.svd(self.dj, compute_uv=False)
        self.regular = sv[:, 1] > 64 * np.finfo(float).eps * sv[:, 0]
        self.inverse_basis = np.zeros_like(self.dj)
        self.inverse_basis[self.regular] = np.linalg.inv(self.dj[self.regular])
        self.lo = self.j.min(axis=1)
        self.hi = self.j.max(axis=1)

    def invert(self, current):
        """Return voltages for an (N,2) array, leaving folds and holes as NaN."""
        values = np.asarray(current, float)
        if values.ndim != 2 or values.shape[1] != 2 or not np.isfinite(values).all():
            raise ValueError("Supply pairs of finite currents")
        out = np.full_like(values, np.nan)
        ambiguous = np.zeros(len(values), bool)
        for i, pair in enumerate(values):
            indices = np.flatnonzero(
                ((self.lo <= pair) & (pair <= self.hi)).all(axis=1)
            )
            if not len(indices):
                continue
            singular = indices[~self.regular[indices]]
            unique_endpoints = []
            if len(singular):
                # A rank-deficient image is a segment or point. Test
                # membership before flagging the inverse as ambiguous.
                for k in singular:
                    verts = self.j[k]
                    a, b = verts[
                        np.argsort(verts[:, np.argmax(np.ptp(verts, axis=0))])[[0, 2]]
                    ]
                    diff = b - a
                    t = (
                        0.0
                        if not diff.any()
                        else np.clip((pair - a) @ diff / (diff @ diff), 0, 1)
                    )
                    if np.max(abs(pair - a - t * diff)) <= 1.0e-14:
                        # The extreme of a rank-one segment can come from
                        # exactly one voltage vertex. Interior points never do.
                        vertices = np.max(abs(verts - pair), axis=1) <= 1.0e-14
                        if (t == 0.0 or t == 1.0) and vertices.sum() == 1:
                            unique_endpoints.extend(self.v[k, vertices])
                        else:
                            ambiguous[i] = True
                            break
            if ambiguous[i]:
                continue
            indices = indices[self.regular[indices]]
            w = np.einsum(
                "ij,ijk->ik", pair - self.j[indices, 0], self.inverse_basis[indices]
            )
            inside = (w >= -1.0e-11).all(axis=1) & (w.sum(axis=1) <= 1 + 1.0e-11)
            if not inside.any() and not unique_endpoints:
                continue
            ids = indices[inside]
            choices = self.v[ids, 0] + np.einsum("ij,ijk->ik", w[inside], self.dv[ids])
            if unique_endpoints:
                choices = np.vstack((choices, unique_endpoints))
            if np.max(np.ptp(choices, axis=0)) > 1.0e-9:
                ambiguous[i] = True
            else:
                out[i] = choices.mean(axis=0)
        return PortInverse(out, np.isfinite(out).all(axis=1), ambiguous)

    def maximum_power(self):
        """Maximize net power over the union of measured voltage triangles."""
        dot = lambda a, b: np.einsum("...i,...i->...", a, b)
        best = -np.inf

        def consider(v, j, valid):
            nonlocal best, operating
            power = np.where(valid, -dot(v, j), -np.inf)
            i = int(np.argmax(power))
            if power[i] > best:
                best = float(power[i])
                operating = (v[i].copy(), j[i].copy())

        operating = None
        for a, b in ((0, 1), (1, 2), (2, 0)):
            v, j = self.v[:, a], self.j[:, a]
            dv, dj = self.v[:, b] - v, self.j[:, b] - j
            consider(v, j, True)
            den = 2 * dot(dv, dj)
            x = np.divide(
                -dot(v, dj) - dot(j, dv), den, out=np.zeros_like(den), where=den > 0
            )
            consider(v + x[:, None] * dv, j + x[:, None] * dj, (x > 0) & (x < 1))
        # Any strict interior maximum is a stationary point. A flat
        # direction through a maximum has the same power on the boundary.
        v, j = self.v[:, 0], self.j[:, 0]
        q = self.dv @ self.dj.transpose(0, 2, 1)
        h = q + q.transpose(0, 2, 1)
        rhs = -(self.dv @ j[:, :, None] + self.dj @ v[:, :, None])
        valid = (h[:, 0, 0] > 0) & (np.linalg.det(h) > 0)
        if valid.any():
            x = np.linalg.solve(h[valid], rhs[valid])[:, :, 0]
            consider(
                v[valid] + np.einsum("ij,ijk->ik", x, self.dv[valid]),
                j[valid] + np.einsum("ij,ijk->ik", x, self.dj[valid]),
                (x >= 0).all(axis=1) & (x.sum(axis=1) <= 1),
            )
        return dict(Pmp_W_cm2=best, voltage_V=operating[0], current_A_cm2=operating[1])

    def series_maximum(self):
        """Open the common lead and optimize JA = −I, JB = I for I≥0."""
        # Intersect each voltage triangle with the zero total-current line.
        candidates = []
        for a, b in ((0, 1), (1, 2), (2, 0)):
            i, j = self.j[:, a].sum(axis=1), self.j[:, b].sum(axis=1)
            x = np.divide(i, i - j, out=np.zeros_like(i), where=i != j)
            valid = (np.minimum(i, j) <= 0) & (np.maximum(i, j) >= 0)
            v = self.v[:, a] + x[:, None] * (self.v[:, b] - self.v[:, a])
            c = self.j[:, a, 1] + x * (self.j[:, b, 1] - self.j[:, a, 1])
            candidates.append((v[:, 0] - v[:, 1], c, valid))
        # Where JA+JB vanishes throughout a triangle all vertices are
        # candidates. The product (VA−VB)*JB has no strict interior
        # maximum under this affine projection, so edges suffice.
        best = -np.inf
        for a, b in ((0, 1), (1, 2), (2, 0)):
            v, j, m = candidates[a]
            w, k, n = candidates[b]
            dv, dj = w - v, k - j
            den = 2 * dv * dj
            x = np.divide(-v * dj - j * dv, den, out=np.zeros_like(j), where=den < 0)
            for t in (0.0, 1.0, np.clip(x, 0, 1)):
                voltage = v + t * dv
                current = j + t * dj
                power = np.where(
                    m & n & (current >= 0) & (voltage >= 0), voltage * current, -np.inf
                )
                index = int(np.argmax(power))
                if power[index] > best:
                    best = float(power[index])
                    op = (float(voltage[index]), float(current[index]))
        if not np.isfinite(best):
            raise ValueError(
                "The measured domain does not span a generating series branch"
            )
        return dict(Pmp_W_cm2=best, Vmp_V=op[0], Jmp_delivered_A_cm2=op[1])
