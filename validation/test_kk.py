"""Analytic, independent ODE and transverse-integral checks for M3."""

from math import asinh, exp, fsum, hypot, pi, sqrt
import unittest

from scipy.integrate import quad

from solver.kk import (Mode, exact_occupation, integrate, occupation_interval,
                       ramp_area_bounds, ramp_tail)


class KKTests(unittest.TestCase):
    def test_vacuum_domain(self):
        for args in (("axis", 0, 1, 0, 0), ("ramp", 1, 1, 1, .5),
                     ("pulse", 2, 0, 1, 1), ("unrecognized", 4, 1, 1, 0)):
            with self.assertRaises(ValueError):
                Mode(*args)

    def test_static_and_pure_circle(self):
        for profile in ("ramp", "pulse", "axis"):
            for A, M, n in ((0., 1.2, 0), (4., 0., 2)):
                m = Mode(profile, A, .5, M, n)
                self.assertEqual(integrate(m, S=4.), (0., 0.))
                self.assertEqual(exact_occupation(m), 0.)
                self.assertLess(integrate(m, S=4., canonical=True)[0], 1e-9)

    def test_analytic_modes_and_symmetry(self):
        for profile in ("pulse", "ramp"):
            for T, n in ((.25, 0), (1., 1), (2., -2)):
                m = Mode(profile, 4., T, 1.2, n)
                beta, drift = integrate(m)
                self.assertLess(drift, 1e-8)
                self.assertLess(abs(beta-sqrt(exact_occupation(m))), 1e-9)
                self.assertEqual(exact_occupation(m),
                                 exact_occupation(Mode(profile, 4., T, 1.2, -n)))

    def test_independent_phase_space(self):
        for profile in ("pulse", "ramp", "axis"):
            for n in (0, 1):
                m = Mode(profile, 4., 1., 1., n)
                beta, drift = integrate(m, S=12.)
                other, invariant = integrate(m, S=12., canonical=True)
                self.assertLess(max(drift, invariant, abs(beta-other)), 1e-8)

    def test_finite_window(self):
        for profile in ("pulse", "ramp", "axis"):
            for n in (0, 1):
                m = Mode(profile, 4., 1., 1., n)
                beta, _ = integrate(m, S=6.)
                ref, _ = integrate(m, S=24.)
                bound = m.tail_bound(6.)
                self.assertLess(abs(asinh(beta)-asinh(ref)), bound+1e-9)
                lo, hi = occupation_interval(beta, bound)
                if profile != "axis":
                    self.assertLessEqual(lo, exact_occupation(m))
                    self.assertLessEqual(exact_occupation(m), hi)

    def test_sudden_ramp(self):
        m = Mode("ramp", 4., 1e-6, 1., 1)
        a, b = m.omega(1.), m.omega(m.r)
        self.assertAlmostEqual(exact_occupation(m), (a-b)**2/(4*a*b), places=11)

    def test_tower_and_asymptotic_rates(self):
        for A, T in ((1., .25), (4., 1.), (12., 1.+12/pi)):
            def pair(n):
                m = Mode("ramp", A, T, 1., n)
                return 2*m.omega(m.r)*exact_occupation(m)/m.r
            self.assertLess(fsum(pair(n) for n in range(4, 120)),
                            ramp_tail(A, T, 1., 3))
        for c in (2., 3.):
            A = 20.
            T = 1.+c*A/(2*pi)
            lo, hi = ramp_area_bounds(A, T)
            leading = exp(3*A-2*pi*T)/(2*pi*pi*T)
            self.assertTrue(leading < lo <= hi < 1.05*leading)

    def test_transverse_integral(self):
        # Direct quadrature using u=r*Omega_in and many more KK levels than
        # in the analytic bounds. Split off the narrow low-momentum region.
        for A, T in ((1., 1.), (4., 1.), (4., 1.+4/pi)):
            r = exp(-A)
            def level(n):
                start = r*hypot(n, 1.)

                def integrand(u):
                    M = sqrt(max(0., (u/r)**2-n*n))
                    m = Mode("ramp", A, T, M, n)
                    return u*m.omega(r)*exact_occupation(m)/(pi*r**3)

                return fsum(quad(integrand, a, b, epsabs=1e-16, epsrel=1e-10)[0]
                            for a, b in ((start, 2*start), (2*start, float("inf"))))

            value = fsum(level(n) for n in range(1, 13))
            lo, hi = ramp_area_bounds(A, T)
            self.assertLess(lo, value)
            self.assertLess(value, hi)
