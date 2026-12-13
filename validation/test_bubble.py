import unittest
from math import acosh, exp, log, pi, sqrt

import numpy as np
from scipy.integrate import quad

from experiments.bubble import cases, check, offsets
from solver.bubble import Ring, Wells


class RingTest(unittest.TestCase):
    def test_israel_and_trajectory(self):
        rows = list(cases())
        self.assertEqual(len(rows), 17)
        for row in rows:
            with self.subTest(case=row['case'], r=row['R0']):
                self.assertEqual(row['observed'], row['predicted'])
                self.assertGreater(min(row['min_beta_plus'], row['min_beta_minus']), 0)
                self.assertLess(row['angular_err'], 3.e-9)
                self.assertLess(row['sign_err'], 3.e-9)
                self.assertLess(row['R2_err'], 5.e-9)

    def test_zero_mass_and_refinement(self):
        for L in (0., .2):
            ring = Ring(.5, L)
            r0 = 1/sqrt(ring.lam)
            self.assertAlmostEqual(ring.rest(r0)[0], 0.)
            t_star = acosh(2)*r0
            loose, tight = [check("zero_mass", ring, r0, tol) for tol in (1.e-5, 1.e-11)]
            self.assertLess(abs(tight["tau_end"]/t_star-1), 1.e-9)
            self.assertLess(tight["R2_err"], loose["R2_err"]*.01)

    def test_critical_and_wrong_sign(self):
        ring = Ring(.5)
        self.assertAlmostEqual(ring.critical, 1/sqrt(3))
        self.assertAlmostEqual(ring.rest(ring.critical)[0], .25)
        self.assertAlmostEqual(Ring(.5, kappa=1.e-10).critical, .5)
        self.assertIsNone(Ring(.5, .5625).critical)
        self.assertGreater(Ring(1.25).lam, 0.)
        self.assertIsNone(Ring(1.25).critical)
        with self.assertRaises(ValueError):
            ring.rest(1.4)  # negative mass
        with self.assertRaises(ValueError):
            Ring(1.25).rest(2.)  # negative exterior normal
        with self.assertRaises(ValueError):
            Ring(1., 1.).rest(2.)  # mu >= 1
        with self.assertRaises(ValueError):
            Ring(-1.)

    def test_temporal_junction_at_rest(self):
        for ring in [Ring(.4, .3), Ring(.5, 1.), Ring(1.25), Ring(.5, .5625)]:
            r0 = .5
            mu, acc = ring.rest(r0)
            bm, bp, _ = ring.factors(r0, 0., mu)
            self.assertAlmostEqual((acc + (ring.c + ring.kappa*ring.delta)*r0)/bm
                                   - (acc + ring.c*r0)/bp, ring.s)


class WellsTest(unittest.TestCase):
    def test_extrema_and_kink(self):
        with self.assertRaises(ValueError):
            Wells(.1, 3.)
        w = Wells(.2, 20., 3., 1.7)
        p = w.base
        for z in (0., 1., w.top):
            self.assertAlmostEqual(p.deriv()(z), 0.)
            self.assertGreater(p.deriv(2)(z)*(-1 if z == w.top else 1), 0.)
        self.assertAlmostEqual(p(1)-p(0), -w.delta)
        sigma = quad(lambda z: 2*w.a*sqrt(w.B*z*z*(1-z)**2/w.kappa), 0., 1.)[0]
        self.assertAlmostEqual(sigma, w.sigma0)

    def test_nec_and_overlap(self):
        for d in offsets():
            w = Wells(d["a"], d["B"])
            z = np.linspace(0., 1., 10001)
            # Independent analytic derivative in z. Grid maximum bounds the cubic-root result.
            tilt = z**2*(3-2*z)
            f = w.B*z**2*(1-z)**2 - w.delta*tilt
            fp = 2*z*(1-z)*(w.B*(1-2*z)-3*w.delta)
            grid = max(f - fp/(2*w.a))
            self.assertLessEqual(grid, d["L_NEC"]*(1+1.e-12))
            self.assertLess(abs(grid/d["L_NEC"]-1), 1.e-7)
            self.assertGreater(d["L_NEC"], d["L_endpoint"])
            if d["overlap"]:
                self.assertLess(w.a, 27*sqrt(3)/2*(w.delta/w.B)**2)
        self.assertEqual([d["a"] for d in offsets() if d["overlap"]], [1.e-5, 2.e-5])

    def test_reconstructed_winding(self):
        w = Wells(log(2), 64.)
        L = 1.05*w.nec_bound()[0]
        x = exp(2*w.a*w.top)
        h = x*1.e-4

        def pressure(t):
            return (w.base(log(t)/(2*w.a))-L)/(2*pi*t)

        px = (pressure(x+h)-pressure(x-h))/(2*h)
        pxx = (pressure(x+h)+pressure(x-h)-2*pressure(x))/h**2
        self.assertGreater(px, 0)
        self.assertAlmostEqual(1+2*x*pxx/px, w.winding_speed_sq(L), places=5)
        self.assertLess(w.winding_speed_sq(L), -3)
        with self.assertRaises(ValueError):
            w.winding_speed_sq(0.)


if __name__ == "__main__":
    unittest.main()
