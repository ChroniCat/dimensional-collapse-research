"""Tests of the optical sum rule and a translating timelike particle barrier."""

import unittest
from math import log

import numpy as np

from experiments.m4 import Front, cases, crossing, integrals


class OpticalChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.samples = {(name, d): integrals(w, d)
                       for name, w in cases().items() for d in (1, -1)}

    def test_ricci_vs_sum_of_squares(self):
        for (name, sign), row in self.samples.items():
            with self.subTest(name=name, sign=sign):
                self.assertLess(row["abs_diff"], 1.e-9)
                cost = -row["ricci_integral"]
                self.assertGreaterEqual(cost+1.e-9, row["cost_lower_bound"])
                if name == "base_only":
                    self.assertLess(abs(cost), 1.e-10)
                else:
                    self.assertGreater(cost, 0.)

    def test_exact_flat_analytic_integral(self):
        for name in ("static", "flat_base", "receding"):
            w = cases()[name]
            for sign in (1, -1):
                expected = -(1-sign*w.v)*5*log(w.r)**2/(7*w.L)
                self.assertAlmostEqual(self.samples[name, sign]["ricci_integral"],
                                       expected, places=10)

    def test_affine_geodesic_including_shift(self):
        w = cases()["mixed"]
        for sign in (-1, 1):
            for s in (-.7, -.1, .1, .5, .8):
                g, gs = w.metric(s)
                k = w.ray(s, sign)
                self.assertLess(abs(k@g@k), 1.e-12)
                self.assertLess(np.linalg.norm((g@k)[2:]), 1.e-12)
                # Finite-difference independent of the analytic first derivative.
                fd = (w.metric(s+1.e-6)[0]-w.metric(s-1.e-6)[0])/2.e-6
                np.testing.assert_allclose(fd, gs, rtol=2.e-7, atol=1.e-8)
                dkds = (w.ray(s+1.e-6, sign)-w.ray(s-1.e-6, sign))/2.e-6
                dk = dkds*(k[1]-w.v*k[0])
                acc = np.einsum("abc,b,c->a", w.connection(s), k, k)
                self.assertLess(np.linalg.norm(dk+acc), 1.e-8)

    def test_area_compensation_and_shift(self):
        for sign in (-1, 1):
            def ric(name):
                return self.samples[name, sign]["ricci_integral"]
            self.assertAlmostEqual(ric("area_fixed"), 2*ric("flat_base"), places=10)
            self.assertAlmostEqual(ric("curved_area_fixed"), 2*ric("curved_base"), places=10)
            self.assertAlmostEqual(ric("mixed"), ric("curved_shear"), places=10)

    def test_width_and_quadrature(self):
        for sign in (-1, 1):
            w = cases()["mixed"]
            ref = self.samples["mixed", sign]["ricci_integral"]
            self.assertAlmostEqual(ref, integrals(w, sign, 96)["ricci_integral"], places=9)
            wide = Front(**{**vars(w), "L": 2.})
            self.assertAlmostEqual(ref, 2*integrals(wide, sign)["ricci_integral"], places=9)

    def test_shift_and_horizon_domains(self):
        with self.assertRaises(ValueError):
            Front(v=.8, a=-1.)
        with self.assertRaises(ValueError):
            crossing(cases()["mixed"])


class ChangedBarrier(unittest.TestCase):
    def test_same_ends_opposite_outcomes(self):
        flat = crossing(cases()["flat_base"])
        curved = crossing(cases()["curved_base"])
        self.assertAlmostEqual(flat["gap_right"], curved["gap_right"])
        self.assertGreater(flat["gap_right"], 0.)
        self.assertLess(curved["gap_mid"], 0.)
        self.assertEqual(flat["observed"], "transmit")
        self.assertEqual(curved["observed"], "reflect")
        self.assertAlmostEqual(curved["left_half_root"], curved["turn_s"], places=8)
        for row in (flat, curved):
            self.assertLess(row["K_drift"], 1.e-8)

    def test_zero_mode_can_reflect_if_lapse_large(self):
        self.assertEqual(crossing(cases()["curved_base"], j=0.)["observed"], "transmit")
        stronger = crossing(Front(a=.8, b=-.2), j=0.)
        self.assertEqual(stronger["observed"], "reflect")
        self.assertLess(stronger["gap_mid"], 0.)
