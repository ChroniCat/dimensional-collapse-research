"""Independent first-order Klein-Gordon flux comparison and interval checks."""

from fractions import Fraction as Q
from math import exp, factorial, hypot, log, log10, sqrt
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from solver.wall_modes import (coefficients, profile_data, radial, level,
                               radius_bounds, time_mode)
from solver import normal
from experiments import thick


def flux_check(profile, n=1, m=0., k=1.):
    """No rescaling or Liouville potential. Evolve R and J=b² dR/ds."""
    shape, c, law = profile_data(profile)
    start, end = 14., -16.
    def ode(q, row):
        v, j, u = row
        b = exp(q)
        z = 1/hypot(b, 1.)
        y, nu, f, T, *_ = shape(z)
        root = sqrt(1+b*b*(1+f))
        eff = m*m*exp(-2*u)+n*n*exp(-4*u)
        return [j/(b*root), b/root*(b*b*eff-.25-k*k)*v,
                .5*c*y*sqrt(nu*f/T)]
    z0 = 1/hypot(exp(start), 1.)
    R0 = 1.
    J0 = -exp(start)*sqrt(1+exp(2*start)*(1+shape(z0)[2]))*(1+sqrt(1+m*m+n*n))
    b = level(profile, .05)
    sol = solve_ivp(ode, (start, end), (R0, J0, log(law(z0))),
                    method="RK45", rtol=2e-10, atol=2e-12, t_eval=[log(b), end])
    if not sol.success:
        raise ArithmeticError(sol.message)
    h = exp(end)
    v, j = sol.y[:2, -1]
    root = sqrt(1+h*h*(1+shape(1/hypot(h, 1.))[2]))
    amplitude = sqrt(h)/2*hypot(v, (.5*root*v+j/h)/k)
    return 2*log10(abs(sol.y[0, 0])*sqrt(b)/amplitude)


class Spectator(unittest.TestCase):
    def test_rational_geometry(self):
        self.assertEqual((thick.C, thick.D), (100, 10000))
        self.assertEqual((normal.AMPLITUDE, normal.DELTA, normal.CIRCLE), (60., 1.e-4, .9))
        for profile in ('thick', 'normal'):
            lo, hi = radius_bounds(profile)
            self.assertGreater(lo, 3)
            self.assertLess(hi, Q(317, 100))
        x = Q(317, 100)
        self.assertLess(sum(x**i/factorial(i) for i in range(16))
                        +x**16/factorial(16)/(1-x/17), 24)
        self.assertGreater(sum(Q(3**i, factorial(i)) for i in range(10)), 20)

    def test_propagation_constants(self):
        # ln 2 > 0.69 by truncation of 2 atanh(1/3).
        self.assertGreater(2*(Q(1, 3)+Q(1, 81)), Q(69, 100))
        self.assertLess((24**4+24**2+Q(3*101, 4))/(2*400**2), Q(104, 100))
        for j, bound in enumerate((56, 108, 128)):
            b = Q(2**j, 25)
            self.assertGreater(((400*b)**2-144)*Q(69, 100)**2/(1+101*(2*b)**2),
                               Q(bound**2, 100))

    def test_potential(self):
        for profile in ('thick', 'normal'):
            shape, c, law = profile_data(profile)
            for q in (-3., -1., 1., 3., 8., 12.):
                b = exp(q)
                u = log(law(1/hypot(1., b)))
                G, Gq, W, uq = coefficients(q, u, .5, 2, shape, c)
                self.assertGreater(W, 4*b*b*exp(-4*u))
                def metric(x):
                    return 1+exp(2*x)*(1+shape(1/hypot(1., exp(x)))[2])
                self.assertLess(abs((metric(q+1e-5)-metric(q-1e-5))/(2e-5)-Gq)/G, 1e-8)
                self.assertLess(2*uq, 1.)

    def test_sturm_liouville(self):
        for profile in ('thick', 'normal'):
            for n in (0, 1):
                got = radial(1., n, profile=profile)[-1]['log10_weight']
                self.assertAlmostEqual(got, flux_check(profile, n=n), delta=5e-7)

    def test_regulators_and_ir(self):
        for profile in ('thick', 'normal'):
            for k in (.001, .002):
                row = radial(k, 1, profile=profile, targets=(.05,))[0]
                val = row['log10_weight']
                self.assertLess(val, (log(6*k*k)+1.04*k-58)/log(10))
                if k == .001:
                    old = val
                else:
                    self.assertLess(abs(val-old-log10(4)), 1e-4)
                    alt = radial(k, 1, profile=profile, targets=(.05,),
                                 q_outer=19., q_inner=-22., rtol=8e-13)[0]
                    self.assertAlmostEqual(val, alt['log10_weight'], delta=1e-6)

    def test_positive_frequency(self):
        for state in ('in', 'euclidean'):
            for k in (.25, 1., 2.):
                for ell in (0, 1, 5):
                    x = time_mode(k, ell, state)
                    self.assertAlmostEqual(x['occupation'], x['exact'], delta=2e-10)
                    self.assertLess(x['wronskian_error'], 1e-10)
            y = time_mode(.5, 3, state, S=16.)
            z = time_mode(.5, 3, state, S=24.)
            self.assertAlmostEqual(y['occupation'], z['occupation'], delta=1e-10)

    def test_reject(self):
        for args in ((-1., 0), (0., 0), (1., .1), (1., 0, -1.)):
            with self.assertRaises(ValueError):
                radial(*args)
        with self.assertRaises(ValueError):
            radial(1., 0, targets=(.01,))
        with self.assertRaises(ValueError):
            time_mode(1., 0, 'unknown')


if __name__ == '__main__':
    unittest.main()
