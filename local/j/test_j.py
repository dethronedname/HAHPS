"""Small manufactured checks of the T/J maps. No molecular input is required."""
import unittest
from collections import Counter

import numpy as np

from local.j.kernel import Endpoint, trajectory


class Fixture:
    """Linear rigid translation constraint for the first triplet, spring for the last pair."""

    mass = np.array([16., 1., 1., 12., 4.])
    force = np.array([[1., -3., 2.], [4., 1., 0.], [-2., 1., 2.],
                      [-3., 1., 0.], [0., 0., -4.]])

    def __init__(self):
        self.count = Counter()
        self.events = []
        self.energy_requests = []

    def endpoint(self, q, node, energy):
        self.events.append("E")
        self.count["endpoint"] += 1
        half = 0.5 * self.force
        b = self.spring(q[-2:]) / 2
        half[-2:] += b
        potential = None
        if energy:
            self.energy_requests.append(node)
            potential = 3 * np.sum((q[-1] - q[-2])**2) - np.sum(q * self.force)
        return Endpoint(half, b, potential)

    @staticmethod
    def spring(q):
        f = 6 * (q[1] - q[0])
        return np.stack([f, -f])

    def listed_half(self, q):
        self.count["mid"] += 1
        self.events.append("M")
        return self.spring(q) / 2

    def water_project(self, q, v):
        self.events.append("P")
        return np.broadcast_to(np.average(v, axis=1, weights=self.mass[:3])[:, None], v.shape)

    def water_drift(self, q, v, h):
        self.events.append("W")
        # The linear position constraint eliminates all relative displacement.
        c = np.broadcast_to(np.average(v, axis=1, weights=self.mass[:3])[:, None], v.shape)
        return q + h * c, c

    def solute_project(self, q, v):
        self.events.append("p")
        return v

    def solute_drift(self, q, v, h):
        self.events.append("s")
        return q + h * v, v


class Maps(unittest.TestCase):
    def setUp(self):
        self.q = np.arange(15, dtype=float).reshape(5, 3) / 8
        self.v = np.zeros_like(self.q)
        self.v[-2:] = [[1, 2, -1], [0, 1, -2]]

    def test_physical_kicks_and_midpoint(self):
        for arm, count, order in (("T", 1, "EWsEPp"), ("J", 2, "EPWPWPsMpsEPp")):
            with self.subTest(arm=arm):
                b = Fixture()
                h = 0.1
                end = list(trajectory(self.q, self.v, b.mass, b, waters=1,
                                      arm=arm, steps=1, h=h, energy_every=1))[-1]
                # Independent kick decomposition: half external impulse at each end,
                # one or two ordinary velocity-Verlet intervals for the spring.
                q = self.q[-2:].copy()
                m = b.mass[-2:, None]
                u = h / count
                kick = h * b.force[-2:] / (2 * m)
                v = self.v[-2:] + kick
                for _ in range(count):
                    v += u * b.spring(q) / (2 * m)
                    q += u * v
                    v += u * b.spring(q) / (2 * m)
                np.testing.assert_allclose(end.q[-2:], q, atol=2e-15, rtol=0)
                np.testing.assert_allclose(end.v[-2:], v + kick, atol=2e-15, rtol=0)
                acc = b.force[:3].sum(axis=0) / b.mass[:3].sum()
                np.testing.assert_allclose(end.q[:3], self.q[:3] + h*h*acc/2, atol=1e-15)
                np.testing.assert_allclose(end.v[:3], np.tile(h*acc, (3, 1)), atol=1e-15)
                self.assertEqual("".join(b.events), order)
                self.assertAlmostEqual(end.potential, 3*np.sum((q[1]-q[0])**2)
                                       - np.sum(end.q * b.force))

    def test_endpoint_reuse_outputs_and_reverse(self):
        for arm in ("T", "J"):
            with self.subTest(arm=arm):
                b = Fixture()
                kw = dict(waters=1, steps=8, arm=arm)
                nodes = list(trajectory(self.q, self.v, b.mass, b, **kw))
                self.assertEqual(b.count["endpoint"], 9)
                self.assertEqual(b.count["mid"], 8 if arm == "J" else 0)
                self.assertEqual(b.energy_requests, [0, 4, 8])
                self.assertEqual([x.index for x in nodes if x.potential is not None], [0, 4, 8])
                end = nodes[-1]
                back = list(trajectory(end.q, -end.v, b.mass, Fixture(), **kw))[-1]
                np.testing.assert_allclose(back.q, self.q, atol=5e-15, rtol=0)
                np.testing.assert_allclose(back.v, -self.v, atol=5e-15, rtol=0)


if __name__ == "__main__":
    unittest.main()
