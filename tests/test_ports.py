"""Independent controls and bounds for the proposed two-port map."""

import json
from pathlib import Path

import unittest

import numpy as np

HERE = Path(__file__).resolve().parent

from helioloop_device.ports import PortMap
from validation.experimental import check as lab

LIMITS = json.loads(
    (HERE.parent / "validation" / "coupled" / "criteria.json").read_text()
)


def sweep(name, diagonal, stride=1):
    """Assemble triangle vertices independently of PortMap internals."""
    va, vb, ja, jb = (s[::stride, ::stride] for s in lab._maps(name, "J"))
    m = PortMap(va[:, 0], vb[0], ja / 1000, jb / 1000, diagonal=diagonal)
    data = np.stack((va, vb, ja / 1000, jb / 1000), axis=2)
    quad = np.stack(
        (data[:-1, :-1], data[:-1, 1:], data[1:, :-1], data[1:, 1:]), axis=2
    )
    quad = quad[np.isfinite(quad).all(axis=(2, 3))]
    tri = [[0, 1, 3], [0, 2, 3]] if diagonal == "main" else [[0, 1, 2], [1, 2, 3]]
    return m, quad[:, tri].reshape(-1, 3, 4)


def bound(tri):
    """Bound power by convex combinations of symmetric pair coefficients."""
    cross = -(tri[:, :, :2] @ tri[:, :, 2:].transpose(0, 2, 1))
    return np.diagonal(cross, axis1=1, axis2=2).max(), (
        (cross + cross.transpose(0, 2, 1)) / 2
    ).max()


def series_bound(tri):
    """Intersect crossing edges using weighted averages of the two vertices."""
    s = tri[:, :, 2:].sum(axis=2)
    assert np.all(s != 0)  # No vertex coincides with the constraint in WB417.
    k, i = np.nonzero((s < 0) != np.roll(s < 0, 1, axis=1))
    assert np.all(k[::2] == k[1::2])
    a, b = np.abs(s[k, i, None]), np.abs(s[k, i - 1, None])
    ends = ((a * tri[k, i - 1] + b * tri[k, i]) / (a + b)).reshape(-1, 2, 4)
    assert np.max(np.abs(ends[:, :, 2:].sum(axis=2))) < 1e-15
    output = (ends[:, :, 0] >= ends[:, :, 1]) & (ends[:, :, 3] >= 0)
    return bound(ends[output][:, None, :])[0], bound(ends)[1]


def roots(tri, query):
    """Independent barycentric area ratios for MS874 ambiguous queries."""
    p = tri[:, :, 2:] - query
    q = np.roll(p, -1, axis=1)
    r = np.roll(p, 1, axis=1)
    areas = q[:, :, 0] * r[:, :, 1] - q[:, :, 1] * r[:, :, 0]
    inside = (areas > 0).all(axis=1) | (areas < 0).all(axis=1)
    w = areas[inside] / areas[inside].sum(axis=1, keepdims=True)
    v = (w[..., None] * tri[inside, :, :2]).sum(axis=1)
    return np.unique(v.round(9), axis=0)


class Controls(unittest.TestCase):
    def test_affine(self):
        # J = G(V - Voc) with nonreciprocal conductances.
        g = np.array([[0.017, 0.002], [-0.001, 0.013]])
        oc = np.array([1.17, -0.96])
        opt = np.linalg.solve(g + g.T, g @ oc)
        expected = -opt @ g @ (opt - oc)
        direction = np.array([1.0, -1.0])
        v_oc = direction @ oc
        resistance = direction @ np.linalg.solve(g, direction)
        i_mp = v_oc / (2 * resistance)
        volt = np.array([[0.0, 0.0], [0.12, -0.37], oc, opt])
        va, vb = np.array([0.0, 0.4, 1.3]), np.array([-1.3, -0.7, 0.0])
        grid = np.stack(np.meshgrid(va, vb, indexing="ij"), axis=-1)
        j = (grid - oc) @ g.T
        for d in ("main", "other"):
            model = PortMap(va, vb, j[..., 0], j[..., 1], diagonal=d)
            inv = model.invert((volt - oc) @ g.T)
            self.assertTrue(inv.covered.all())
            err = np.max(abs(inv.voltage - volt))
            self.assertLessEqual(err, LIMITS["affine_inverse_V"])
            series = model.series_maximum()
            net = model.maximum_power()
            self.assertAlmostEqual(series["Vmp_V"], v_oc / 2)
            self.assertAlmostEqual(series["Jmp_delivered_A_cm2"], i_mp)
            self.assertLessEqual(
                abs(series["Pmp_W_cm2"] - i_mp * v_oc / 2), LIMITS["affine_power_W_cm2"]
            )
            self.assertLessEqual(
                abs(net["Pmp_W_cm2"] - expected), LIMITS["affine_power_W_cm2"]
            )
            self.assertLess(series["Pmp_W_cm2"], net["Pmp_W_cm2"])

    def test_edge_fold_hole(self):
        a, b = np.meshgrid([0.0, 1.0, 2.0], [0.0, 1.0], indexing="ij")
        fold = PortMap(a[:, 0], b[0], abs(a - 1), b)
        ans = fold.invert([[0.0, 0.5], [0.2, 0.5], [1.1, 0.5]])
        self.assertEqual(ans.covered.tolist(), [True, False, False])
        self.assertEqual(ans.ambiguous.tolist(), [False, True, False])
        self.assertTrue(np.isnan(ans.voltage[1:]).all())
        j = a.copy()
        j[-1, -1] = np.nan
        hole = PortMap(a[:, 0], b[0], j, b)
        self.assertFalse(hole.invert([[1.1, 0.2]]).covered.item())
        # P = (3-a)a + (1-b)b, restricted to a <= 1.
        edge = PortMap(a[:, 0], b[0], j - 3, b - 1)
        self.assertAlmostEqual(edge.maximum_power()["Pmp_W_cm2"], 2.25)

    def test_measured(self):
        lab.verify_sources()
        for device in (lab.WB, lab.MS):
            x, y, a, b = lab._maps(device, "V")
            series = device == lab.WB
            select = (
                ((x == -y) & (y >= 0) & (a >= b))
                if series
                else ((x >= 0) & (y >= 0) & (a <= 0) & (b <= 0))
            )
            obs = np.stack([a[select], b[select]], axis=1)
            current = np.stack([x[select], y[select]], axis=1) / 1000
            for d in ("main", "other"):
                for stride in (1, 2):
                    m, tri = sweep(device, d, stride)
                    sol = m.invert(current)
                    error = sol.voltage[sol.covered] - obs[sol.covered]
                    if series:
                        error = error[:, 0] - error[:, 1]
                    op = m.series_maximum() if series else m.maximum_power()
                    print(
                        device,
                        d,
                        stride,
                        sol.covered.sum(),
                        len(current),
                        np.sqrt(np.mean(error**2, axis=0)),
                        op["Pmp_W_cm2"] * 1000,
                    )
                    if stride != 1:
                        continue
                    self.assertEqual(sol.covered.sum(), 25 if series else 761)
                    self.assertEqual(sol.ambiguous.sum(), 0 if series else 3)
                    self.assertTrue(np.all(sol.covered ^ sol.ambiguous))
                    if not series:
                        counts = [
                            len(roots(tri, query)) for query in current[sol.ambiguous]
                        ]
                        self.assertEqual(
                            counts, [7, 11, 7] if d == "main" else [5, 13, 9]
                        )
                    lower, upper = bound(tri)
                    self.assertAlmostEqual(lower, upper, delta=1e-12)
                    self.assertAlmostEqual(
                        m.maximum_power()["Pmp_W_cm2"], lower, delta=1e-12
                    )
                    if series:
                        lower, upper = series_bound(tri)
                        self.assertAlmostEqual(lower, upper, delta=1e-12)
                        self.assertAlmostEqual(op["Pmp_W_cm2"], lower, delta=1e-12)


if __name__ == "__main__":
    unittest.main()
