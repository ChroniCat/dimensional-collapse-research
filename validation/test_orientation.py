"""Independent checks on rotation, centring, contacts, topology and accuracy."""
import unittest
from math import radians

import numpy as np

from solver.falling_material import integrate
from solver.material import sphere
from solver.orientation import measure, start, topology


class Orientation(unittest.TestCase):
    def test_geometry(self):
        for size, nodes, edges in ((3, 55, 216), (4, 141, 624), (5, 249, 1164)):
            net = sphere(2, size)
            self.assertEqual((len(net.q0), net.bonds.sum()), (nodes, edges))
            q, v = start(net, 26.864)
            self.assertTrue(np.all(v == 0))
            np.testing.assert_allclose(q.T@q, net.q0.T@net.q0, atol=1e-10)
            q2, v2 = start(net, 26.864, .01, 102)
            for vec in (q2, v2):
                np.testing.assert_allclose(vec.mean(axis=0), 0., atol=1e-14)
            self.assertGreater(np.linalg.norm(q2-q), .005)
            self.assertGreater(np.linalg.norm(v2), .05)
        with self.assertRaises(ValueError):
            start(net, 25, -.01)

    def test_graph(self):
        i = np.array([0, 2, 3])
        j = np.array([1, 3, 4])
        count, largest, labels = topology(6, i, j, np.array([False, True, True]))
        self.assertEqual((count, largest), (4, 3))
        np.testing.assert_array_equal(labels, [0, 1, 2, 2, 2, 5])

    def test_all_pairs_reference(self):
        angle, step = 22.5, .002
        r, (q, planes, group, i, j, live, clocks) = measure(angle, step=step)
        net, frames, d = integrate(2., step, 5*step, rotation=radians(angle), background='normal')
        np.testing.assert_allclose(q, frames[-1]['q'], atol=2e-11)
        np.testing.assert_array_equal(live, frames[-1]['live'][net.bonds])
        np.testing.assert_array_equal(clocks, d['broken_at'][net.bonds])
        self.assertAlmostEqual(r['smallest'], d['min_principal'], places=11)
        self.assertAlmostEqual(r['rel_error'], d['rel_error'], places=10)
        edges = set(zip(i[live & (planes[i] != planes[j])], j[live & (planes[i] != planes[j])]))
        self.assertEqual(edges, {(17, 27), (27, 37)})
        self.assertEqual(r['largest'], 37)

    def test_principal(self):
        # Thin direction is not necessarily a coordinate axis.
        q = sphere(2).q0@np.diag([.1, 1., 2.])
        p = np.pi/4
        R = np.array([[np.cos(p), np.sin(p), 0], [-np.sin(p), np.cos(p), 0], [0, 0, 1]])
        y = q@R
        self.assertGreater(min(np.sqrt(np.sum(y*y, axis=0)/48)), .7)
        self.assertAlmostEqual(np.linalg.svd(y, compute_uv=False)[-1]/np.sqrt(48), .1)

    def test_symmetry_and_refinement(self):
        a, _ = measure(27.5, step=.002)
        for angle in (-27.5, 62.5):
            b, _ = measure(angle, step=.002)
            for k in ('broken', 'components', 'largest', 'smallest', 'first_break', 'min_gap'):
                self.assertAlmostEqual(a[k], b[k], places=10)
        self.assertEqual(a['largest'], 55)
        self.assertLess(measure(27.5, step=.001)[0]['rel_error'], .4*a['rel_error'])


if __name__ == '__main__':
    unittest.main()
