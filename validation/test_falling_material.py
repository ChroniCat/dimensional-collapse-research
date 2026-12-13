"""Checks for the relative geodesics, curvature and local lattice propagation."""
import unittest
from math import exp, sqrt

import numpy as np

from experiments.falling_material import tidal_rows
from experiments.thick import excursion
from solver import normal
from solver.falling_material import anchors, coefficients, curvature, grid, integrate, path, tide

BACKGROUNDS = ("thick", "normal")


class FallingMaterial(unittest.TestCase):
    def test_constraints(self):
        for bg in BACKGROUNDS:
            rows = list(tidal_rows(bg))
            self.assertEqual(len(rows), 52)
            for r in rows:
                self.assertLess(max(r["tensor_error"], r["trace_error"]), 2e-8)
                self.assertLess(r["ricci_trace"], 0.)
            self.assertGreater(rows[-1]["kz"], 500)
            self.assertLess(rows[-1]["ky"], -500)

    def test_direct_metric(self):
        # Difference L, r and G in log b independently of the analytic formulae.
        for bg in BACKGROUNDS:
            sol, pmax = path(background=bg)

            def metric(q):
                b = exp(q)
                z = 1/sqrt(1+b*b)
                if bg == "normal":
                    r = normal.radius(z)
                    f = normal.geo(z)[2]
                else:
                    r = exp(-excursion(z))
                    f = 100*z**8/(.0001+z)**7
                L = b/r
                return np.array([L, r, sqrt(1+b*b*(1+f))/L])

            for p in np.linspace(0., pmax, 9):
                q, u = sol(p)[:2]
                h = .001
                a, b, c, d, e = [metric(q+k*h) for k in (-2, -1, 0, 1, 2)]
                l, r, J = c
                self.assertAlmostEqual(exp(u), r, places=12)
                fp = (a-8*b+8*d-e)/(12*h)
                fpp = (-a+16*b-30*c+16*d-e)/(12*h*h)
                lp, rp = (J*fp)[:2]
                lpp, rpp = (J*(fp[2]*fp+J*fpp))[:2]
                _, _, kx, A, B, C = coefficients(q, u, bg)
                np.testing.assert_allclose([kx, A, B, C], [-lpp/l, lp/l, rp/r, rpp/r],
                                           rtol=3e-7, atol=5e-9)

    def test_curvature_gradient(self):
        # In the parallel frame the timelike covariant derivative is just d/dlambda.
        for bg in BACKGROUNDS:
            sol, end = path(background=bg)

            def k(x):
                return tide(*sol(x)[:2], x, bg)

            for p in np.linspace(0., end, 11)[1:-1]:
                q, u, t, _, _, tau = sol(p)
                h = 2e-5
                dk = (k(p+h)-k(p-h))/(sol(p+h)[2]-sol(p-h)[2])
                _, grad = curvature(q, u, p, tau, bg)
                np.testing.assert_allclose(-grad[0, 0, 1:, 0, 1:].diagonal(), dk,
                                           rtol=5e-6, atol=2e-6)

    def test_clock_and_free_limit(self):
        for bg in BACKGROUNDS:
            p, t, K, ix = grid(background=bg)
            self.assertLess(max(np.diff(p)), .00500001)
            self.assertLess(max(np.diff(t)), .00100001)
            self.assertGreater(min(np.diff(t)), 0.)
            net, frames, stats = integrate(0, background=bg)
            ref = anchors(background=bg)
            for row, f in zip(ref, frames):
                factors = [row[k] for k in ("radial", "azimuthal", "compact")]
                np.testing.assert_allclose(f["q"], net.q0*factors, atol=4e-6)
            self.assertLess(stats["min_order_x"], -.45)
            self.assertLess(stats["min_principal"], 1e-5)

    def test_unloaded_and_reflection(self):
        net, frames, diag = integrate(2., step=.005, dp=.02, unloaded=True)
        np.testing.assert_allclose(frames[-1]["q"], net.q0, atol=2e-13)
        self.assertFalse(frames[-1]["broken"])
        for contact in (False, True):
            net, frames, diag = integrate(2., step=.002, dp=.01, contact_only=contact)
            self.assertGreater(diag["min_principal"], .3)
            for row in frames:
                q = row["q"]
                self.assertGreaterEqual(np.min(q*net.q0), 0.)
                np.testing.assert_allclose(q.T@q, np.diag((q*q).sum(axis=0)), atol=1.e-9)
            self.assertEqual(frames[-1]["broken"], 0 if contact else 144)

    def test_loaded_refinement(self):
        for bg in BACKGROUNDS:
            errors = []
            for dt in (.002, .001):
                _, frames, diag = integrate(2., dt, 5*dt, background=bg)
                self.assertEqual(frames[-1]["broken"], 144)
                self.assertAlmostEqual(frames[-1]["largest"], 13/55)
                self.assertLess(diag["local_step"], .3)
                errors.append(diag["rel_error"])
            self.assertLess(errors[1], .4*errors[0])


if __name__ == '__main__':
    unittest.main()
