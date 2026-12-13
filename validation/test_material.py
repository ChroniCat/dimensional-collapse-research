"""Mechanical, geometric and time-resolution checks for the material model."""
import unittest

import numpy as np
from scipy.integrate import quad

from solver.material import clock, connectivity, forces, launch, pulse, run, sphere


class MaterialTests(unittest.TestCase):
    def test_no_internal_zero_modes(self):
        net = sphere()
        np.testing.assert_array_equal(np.bincount(net.layers), [13, 6, 36])
        a, elastic, live = forces(net.q0, net, net.bonds)
        self.assertEqual(live.sum(), 216)
        self.assertEqual(connectivity(net, live), (1, 1.))
        self.assertLess(abs(a).max(), 1e-14)
        self.assertLess(elastic, 1e-26)
        # Hessian at rest = weighted rigidity matrix transposed times itself.
        q, i, j = net.q0, net.i[live], net.j[live]
        rigidity = np.zeros((len(i), len(q), 3))
        directions = np.sqrt(net.stiffness[live])[:, None]*(q[i]-q[j])
        rigidity[np.arange(len(i)), i] = directions
        rigidity[np.arange(len(i)), j] = -directions
        rigidity = rigidity.reshape(len(i), -1)
        spectrum = np.linalg.eigvalsh(rigidity.T@rigidity)
        self.assertLess(abs(spectrum[:6]).max(), 1e-12)
        self.assertGreater(spectrum[6], .10)

    def test_launch(self):
        q, v = launch(sphere(), kick=.01)
        np.testing.assert_allclose(v.sum(axis=0), 0., atol=1e-15)
        np.testing.assert_allclose(np.cross(q, v).sum(axis=0), 0., atol=1e-15)
        self.assertAlmostEqual(np.sqrt((v*v).sum()/len(q)), .01)

    def test_pair_forces_are_gradients(self):
        net = sphere(2.)
        v = np.random.default_rng(17).standard_normal(net.q0.shape)
        for stretch in (.96, 1.04):
            q = net.q0*stretch
            a, _, live = forces(q, net, net.bonds)
            np.testing.assert_allclose(a.sum(axis=0), 0., atol=1e-13)
            np.testing.assert_allclose(np.cross(q, a).sum(axis=0), 0., atol=1e-13)
            eps = 1e-6
            dU = (forces(q+eps*v, net, live)[1]-forces(q-eps*v, net, live)[1])/(2*eps)
            self.assertAlmostEqual(dU, -np.sum(a*v), places=7)

    def test_break_cost_no_healing_and_contact(self):
        net = sphere()
        b = net.failure.min()
        old = net.bonds & (net.failure == b)
        _, U, _ = forces(net.q0*(1+b-1e-7), net, old)
        cost = np.sum(2*net.stiffness[old]*(b/np.pi)**2)
        self.assertAlmostEqual(U, cost, places=10)
        _, _, live = forces(net.q0*(1+b+1e-7), net, old)
        self.assertFalse(live.any())
        self.assertEqual(connectivity(net, live), (55, 1/55))
        _, U, _ = forces(net.q0*1.01, net, live)
        self.assertEqual(U, 0.)
        a, U, _ = forces(net.q0*.99, net, live)
        self.assertGreater(U, 0.)
        self.assertGreater((a*net.q0).sum(), 0.)

    def test_clock_and_axial_free_motion(self):
        t, h, D, frames = clock(4., .02)
        self.assertTrue(np.all(h > 0))
        self.assertLessEqual(h.max(), .02+1e-13)
        self.assertAlmostEqual(h.sum(), quad(lambda x: np.exp(4/(1+x*x)), -5, 5)[0], places=8)
        np.testing.assert_allclose(D.sum(axis=1), 0.)
        np.testing.assert_allclose(pulse(t[frames], 0.)[0], 0.)
        _, out, _ = run(4., omega=0., coordinate_rest=True, dt=.003125)
        measured = np.array([f["axial"]/out[0]["axial"] for f in out])
        np.testing.assert_allclose(measured, np.exp(4/26-4/(1+t[frames]**2)), rtol=8e-5)

    def test_unloaded_kick(self):
        _, out, cracks = run(1., omega=2., kick=.01, dt=.02, unloaded=True)
        self.assertFalse(cracks)
        self.assertEqual(out[-1]["work"], 0.)
        self.assertLess(max(abs(f["energy_error"]) for f in out), .002*out[0]["kinetic"])

    def test_fracture_refinement(self):
        errors = []
        for dt in (.05, .025):
            _, out, cracks = run(4., omega=2., dt=dt)
            self.assertEqual(len(cracks), 44)
            self.assertEqual(out[-1]["components"], 9)
            self.assertGreater(out[-1]["heat"], 0.)
            errors.append(max(abs(f["energy_error"]) for f in out))
        self.assertLess(errors[1], .5*errors[0])


if __name__ == "__main__":
    unittest.main()
