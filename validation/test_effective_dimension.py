"""Independent spectral representations and physical-lapse checks."""
from math import cos, exp, factorial, log, pi, sin, sqrt
from fractions import Fraction
import unittest

import numpy as np

from solver.effective_dimension import (
    heat_observables, heat_bounds, radius_envelope, instantaneous_observables,
    lift_controls, momentum_green_excess, position_green_excess)


class EffectiveDimensionTests(unittest.TestCase):
    def test_fourier_heat_and_derivative(self):
        for alpha in (.03, .2, .7, pi, 5., 30., 650.):
            n = np.arange(-100, 101, dtype=float)
            terms = np.exp(-alpha*n*n)
            theta = terms.sum()
            expected = 2+2*alpha*(n*n*terms).sum()/theta
            r = heat_observables(1., alpha)
            self.assertAlmostEqual(r['theta'], theta, places=13)
            self.assertAlmostEqual(r['spectral_dimension'], expected, places=13)
            h = 1e-4
            f = lambda x: heat_observables(1., alpha*exp(x))['log_heat_kernel']
            derivative = (f(-2*h)-8*f(-h)+8*f(h)-f(2*h))/(12*h)
            self.assertAlmostEqual(-2*derivative, expected, places=9)
        self.assertGreater(heat_observables(1., 650.)['excess_over_two'], 0)

    def test_image_kernel_and_uniform_radius_bound(self):
        for radius, diffusion in ((.2, .003), (.7, .4), (1.1, 8.)):
            k = np.arange(-80, 81, dtype=float)
            images = np.exp(-pi*pi*radius*radius*k*k/diffusion).sum()
            expected = images/(4*pi*diffusion)**1.5
            self.assertAlmostEqual(
                heat_observables(radius, diffusion)['heat_kernel']/expected, 1., places=13)
        upper = radius_envelope(.5, 1.)
        for radius in np.linspace(.03, .5, 61):
            value = heat_observables(radius, 1.)
            self.assertLessEqual(value['excess_over_two'], upper['dimension_excess_bound'])
            self.assertLessEqual(value['zero_mode_relative_error'], upper['heat_relative_bound'])
        for alpha in np.linspace(1., 20., 80):
            r = heat_observables(1., alpha)
            b = heat_bounds(alpha)
            # Evaluating two asymptotically equal analytic expressions in
            # binary64 is not directed rounding; allow its relative ulps.
            self.assertLessEqual(r['excess_over_two'], b['dimension_excess_bound']*(1+2e-13))
            self.assertLessEqual(r['zero_mode_relative_error'], b['heat_relative_bound']*(1+2e-13))

    def test_green_functions_against_mode_sums(self):
        n = np.arange(1, 20001, dtype=float)
        for x in (.00001, .04, .3, 2.):
            partial = 2*np.sum(x*x/(n*n+x*x))
            total = momentum_green_excess(x)
            # Integral-tail enclosure, independent of the coth formula.
            self.assertGreaterEqual(total-partial, -2e-15)
            self.assertLessEqual(total-partial, 2*x*x/20000+2e-14)
            self.assertLessEqual(total, pi*pi*x*x/3+2e-14)
        for x in (.03, .2, 2., 20.):
            partial = 2*np.exp(-n*x).sum()
            self.assertAlmostEqual(position_green_excess(x), partial, places=12)

    def test_conservative_rational_certificates(self):
        # Elementary constants used to establish J(pi)<1/2 and a durable
        # <1% Euclidean momentum-resolvent correction after capture.
        taylor = sum(Fraction(31, 10)**k/factorial(k) for k in range(13))
        self.assertGreater(taylor, 22)
        self.assertLess(Fraction(11, 4)**2, 8)
        self.assertLess(Fraction(11, 4), Fraction(6, 5)**6)
        bound = (Fraction(4500, 961)*Fraction(10, 7)
                 +Fraction(450, 124)*Fraction(6, 7))/21
        self.assertLess(bound, Fraction(1, 2))
        self.assertLess(Fraction(22, 7)**2, 10)
        self.assertEqual(Fraction(10, 3)*Fraction(21, 400)**2, Fraction(147, 16000))
        self.assertLess(Fraction(147, 16000), Fraction(1, 100))
        self.assertGreater(Fraction(400, 21)**2, 360)
        self.assertGreater(sum(Fraction(3)**k/factorial(k) for k in range(11)), 20)
        self.assertLess(Fraction(2880, 20**120), Fraction(22, 10**154))

    def test_lift_uses_proper_time(self):
        # An independently prescribed on-shell local history.  Its U' is
        # inferred from the scalar equation, not from lift_controls.
        eps, rstar, t = 3e-3, .4, .7
        u = lambda x: .2*sin(x)
        v = lambda x: .2*cos(x)
        h = lambda x: .8-.04*(x+.5*sin(2*x))
        loga = lambda x: .8*x-.02*x*x+.01*(cos(2*x)-1)
        du_potential = .4*sin(t)-4*h(t)*v(t)
        actual = lift_controls(u(t), v(t), h(t), du_potential, eps, rstar)
        dt = 1e-4
        diff = lambda f: (f(t-2*dt)-8*f(t-dt)+8*f(t+dt)-f(t+2*dt))/(12*dt)
        Hxy = eps*exp(u(t))*diff(lambda x: loga(x)-u(x))
        Hc = eps*exp(u(t))*diff(u)
        radius = rstar*exp(u(t))
        self.assertAlmostEqual(actual['hubble_radius_xy'], radius*Hxy, places=12)
        self.assertAlmostEqual(actual['hubble_radius_circle'], radius*Hc, places=12)
        Hxf = lambda x: eps*exp(u(x))*(h(x)-v(x))
        Hcf = lambda x: eps*exp(u(x))*v(x)
        ax = eps*exp(u(t))*diff(Hxf)+Hxy*Hxy
        ac = eps*exp(u(t))*diff(Hcf)+Hc*Hc
        independent = radius*radius*max(abs(ax), abs(ac), Hxy*Hxy, abs(Hxy*Hc))
        self.assertAlmostEqual(actual['curvature_radius_squared'], independent, places=12)

    def test_operational_modes_and_invalid_inputs(self):
        before = instantaneous_observables(38.5, .1)
        after = instantaneous_observables(.385, .1)
        self.assertEqual(before['kk_modes_below_or_at_energy'], 7)
        self.assertEqual(after['kk_modes_below_or_at_energy'], 1)
        self.assertAlmostEqual(before['spectral_dimension'], 3., places=13)
        self.assertLess(after['excess_over_two'], 1e-280)
        self.assertLess(after['momentum_green_relative_error'], .005)
        with self.assertRaises(ValueError):
            heat_observables(0., 1.)
        with self.assertRaises(ValueError):
            radius_envelope(2., 1.)
        with self.assertRaises(ValueError):
            instantaneous_observables(1., -1.)
        with self.assertRaises(ValueError):
            momentum_green_excess(-1.)


if __name__ == '__main__':
    unittest.main()
