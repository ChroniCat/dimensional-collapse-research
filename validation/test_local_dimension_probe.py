"""Finite-duration causal signals: normalization, independent integrals, errors."""
from math import cos, exp, gamma, pi, sin, sqrt
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import j0

from solver import local_dimension_probe as lp


class LocalDimensionProbe(unittest.TestCase):
    def test_compact_packet_and_pulse_normalizations(self):
        for d in (2, 3):
            area = 2*pi**(d/2)/gamma(d/2)
            for radius in (.7, 1., 3.):
                l2 = quad(lambda r: area*r**(d-1)*lp.spatial_profile(r, d, radius)**2,
                          0, radius, epsabs=1e-13)[0]
                l1 = quad(lambda r: area*r**(d-1)*lp.spatial_profile(r, d, radius),
                          0, radius, epsabs=1e-13)[0]
                self.assertAlmostEqual(l2, 1., delta=8e-15)
                self.assertAlmostEqual(l1*l1, lp.spatial_l1_squared(d, radius), delta=2e-13)
                self.assertEqual(lp.spatial_profile(radius*1.1, d, radius), 0.)
        for width in (.1, .5, 2.):
            norm = quad(lambda t: lp.temporal_profile(t, width), -width, width)[0]
            self.assertAlmostEqual(norm, 1., delta=5e-15)
            self.assertEqual(lp.temporal_profile(1.01*width, width), 0.)

    def test_bessel_transforms_against_profile_integrals(self):
        for k in (0., .01, .5, 3., 11.):
            h = quad(lambda t: lp.temporal_profile(t, .5)*cos(k*t), -.5, .5,
                     epsabs=2e-13)[0]
            self.assertAlmostEqual(h, lp.temporal_transform(k, .5), delta=3e-14)
            for d in (2, 3):
                area = 2*pi**(d/2)/gamma(d/2)
                angular = lambda r: j0(k*r) if d == 2 else np.sinc(k*r/pi)
                value = quad(lambda r: area*r**(d-1)*lp.spatial_profile(r, d, 1.)*angular(r),
                             0, 1, epsabs=2e-13)[0]
                self.assertAlmostEqual(value, lp.spatial_transform(k, d, 1.), delta=3e-14)

    def test_sobolev_constants_for_rigorous_fourier_tail(self):
        temporal = 2*quad(lambda u: abs(72*u-120*u**3), 0, 1,
                          points=[sqrt(3/5)], epsabs=2e-13)[0]/lp.ball_integral(1, 3)
        self.assertAlmostEqual(temporal, 273/8, delta=4e-14)
        for d, expected in ((2, 672/5), (3, 585/2)):
            area = 2*pi**(d/2)/gamma(d/2)
            value = quad(lambda r: area*r**(d-1)*(6*(1-r*r)*((d+4)*r*r-d))**2,
                         0, 1, epsabs=1e-12)[0]/lp.ball_integral(d, 6)
            self.assertAlmostEqual(value, expected, delta=6e-13)

    def test_strict_three_dimensional_zero_and_two_dimensional_positive_signal(self):
        for delay in (7.1, 8., 12.):
            protocol = lp.Protocol(delay=delay)
            bounds = lp.signal_bounds(protocol)
            initial = lp.fourier_response(3, protocol)
            final = lp.fourier_response(2, protocol)
            positive = lp.positive_position_response(protocol, 8, 16, 8)
            self.assertLess(abs(initial['response']), initial['truncation_bound']+5e-14)
            self.assertLess(abs(final['response']-positive), 4e-10)
            self.assertGreater(positive, bounds['final_lower'])
            self.assertLess(positive, bounds['final_upper'])
            self.assertGreater(bounds['final_lower'], 0.)
        with self.assertRaises(ValueError):
            lp.signal_bounds(lp.Protocol(delay=7.))

    def test_scale_invariance_of_normalized_massless_channel(self):
        reference = lp.fourier_response(2)['response']
        for scale in (.25, 2., 20.):
            scaled = lp.Protocol(scale, .5*scale, 4*scale, 8*scale)
            actual = lp.fourier_response(2, scaled, cutoff=64/scale)['response']
            self.assertAlmostEqual(actual, reference, delta=8e-16)
            self.assertAlmostEqual(lp.signal_bounds(scaled)['final_lower'],
                                   lp.signal_bounds(lp.Protocol())['final_lower'], delta=3e-17)

    def test_kk_leakage_bound_without_frequency_projection(self):
        # Exact block-diagonal unitaries; the heavy block may have arbitrary phases.
        rng = np.random.default_rng(9127)
        for eps_a, eps_b in ((.02, .03), (.5, .7), (0., .8)):
            a = rng.normal(size=5)+1j*rng.normal(size=5)
            b = rng.normal(size=5)+1j*rng.normal(size=5)
            a = eps_a*a/np.linalg.norm(a)
            b = eps_b*b/np.linalg.norm(b)
            phases = np.exp(1j*rng.uniform(-pi, pi, 5))
            heavy = np.vdot(b, phases*a)
            self.assertLessEqual(abs(heavy), eps_a*eps_b+1e-15)
        budget = lp.robustness_budget(lp.Protocol(), .02, .02, 1e-5)
        self.assertLess(budget['initial_absolute_upper'], .0005)
        self.assertGreater(budget['final_lower'], .0024)
        self.assertGreater(budget['separation_gap'], .0019)

    def test_duhamel_operator_bound_with_noncommuting_perturbation(self):
        base = np.array([[.1, .7], [.7, -.2]])
        perturbation = np.array([[.04, .03j], [-.03j, -.01]])
        norm = np.linalg.norm(perturbation, 2)
        self.assertGreater(np.linalg.norm(base@perturbation-perturbation@base), .01)
        for time in (.1, 1., 9.):
            difference = expm(-1j*time*(base+perturbation))-expm(-1j*time*base)
            self.assertLessEqual(np.linalg.norm(difference, 2), time*norm+1e-14)

    def test_late_diamond_repetition_and_weak_coupling(self):
        for start in (0., 1e2, 1e6):
            row = lp.diamond_bound(absolute_start=start)
            self.assertEqual(row['diamond_s_lower'], -5.5)
            self.assertEqual(row['diamond_s_upper'], 5.5)
            self.assertEqual(row['phi_max'], -25.)
            self.assertEqual(row['coupling_max'], exp(-25))
        # Every sampled connecting causal event obeys the conservative S bound.
        rng = np.random.default_rng(8213)
        for _ in range(1000):
            start = rng.uniform(-.5, .5)
            finish = rng.uniform(7.5, 8.5)
            middle = rng.uniform(start, finish)
            sa, sb = rng.uniform(-1, 1, 2)
            maximum = min(sa+middle-start, sb+finish-middle)
            minimum = max(sa-middle+start, sb-finish+middle)
            self.assertLessEqual(maximum, 5.5)
            self.assertGreaterEqual(minimum, -5.5)


if __name__ == '__main__':
    unittest.main()
