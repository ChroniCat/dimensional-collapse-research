"""Independent controls for neutral probes in a Melvin magnetic universe."""

import unittest
from math import sqrt

import numpy as np

from experiments.melvin import (H, case, field_check, outer_root, rows,
                                target_rho, threshold, trace)


class Melvin(unittest.TestCase):
    def test_maxwell_source(self):
        for rho in (.25, .5, 1., 2., 4., 8., 20., 80.):
            data = field_check(rho)
            self.assertGreater(data["eight_pi_density"], 0.)
            self.assertLess(data["max_relative_residual"], 1.e-9)
            self.assertLess(data["trace_abs"], 1.e-12)

    def test_inverse_selects_outer_branch(self):
        for radius in (.05, .5, .8, .99):
            rho = target_rho(radius)
            self.assertGreater(rho, 2.)
            self.assertAlmostEqual(rho/H(rho), radius)
        for invalid in (0., -1., 1., 1.01):
            with self.assertRaises(ValueError):
                target_rho(invalid)

    def test_zero_mode_turns_and_threshold(self):
        self.assertAlmostEqual(outer_root(1., 0.), 2*sqrt(2*sqrt(2)-1))
        self.assertAlmostEqual(case(.05, 1., 0.)["R_turn"], .956145157585, places=10)
        self.assertAlmostEqual(threshold(.05, 0.), 799.4990617174, places=8)
        self.assertGreater(threshold(.05, .1), threshold(.05, 0.))
        radius = 1.e-5
        self.assertAlmostEqual(threshold(radius, 0.)*radius**2, 2., places=7)
        self.assertAlmostEqual(threshold(radius, .1)*radius**3, .2, places=7)

    def test_proper_time_geodesic_vs_potential(self):
        data = list(rows())
        self.assertEqual(len(data), 20)
        self.assertEqual({r["observed"] for r in data}, {"turn_before", "touch_band", "cross"})
        for r in data:
            with self.subTest(p=r["p_local"], j=r["j"]):
                self.assertEqual(r["observed"], r["prediction"])
                self.assertLess(r["rho_rel_error"], 2.e-9)
                self.assertLess(r["E_rel_error"], 1.e-9)
                self.assertLess(r["J_abs_error"], 1.e-9)
                self.assertLess(r["mass2_abs_error"], 1.e-7)

    def test_axial_boost_and_reversing_angular_momentum(self):
        plus = trace(2., .45)
        minus = trace(2., -.45, 1.5)
        self.assertAlmostEqual(plus.t[-1], minus.t[-1], places=9)
        self.assertAlmostEqual(plus.y[1, -1], minus.y[1, -1], places=9)
        self.assertAlmostEqual(plus.y[3, -1], -minus.y[3, -1], places=9)
        np.testing.assert_allclose(H(minus.y[1])**2 * minus.y[6], 3., rtol=1.e-10)


if __name__ == "__main__":
    unittest.main()
