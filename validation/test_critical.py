"""Rational family enclosures and independent curvature diagnostics."""
from fractions import Fraction as Q
from math import exp, log, sqrt
import unittest

from scipy.integrate import quad

from solver.critical import at, comparison, distance, frame
from validation.normal_proof import I, squared_bounds
from validation.test_vector import squared_signs


def certify():
    # c itself is irrational. Only c² enters the squared inequalities.
    def tests(X, v, f, unit, tail=False):
        row = squared_bounds(Q(1, 2), X, v, f, unit)[0]
        # The tangent sector is independent of c. For x>=100 use the same
        # exact P0/P1 identity and analytic signs as validation.test_family.
        return (row[:-1] if tail else row)+squared_signs(Q(1, 2), X, v, f, unit)
    todo, count = [I(1, 100)], 0
    while todo:
        x = todo.pop()
        v = 1/x**4
        X = I(0, Q(1, 10**16))*(x**4-1)
        f = Q(3, 5)*x*(1-v)*(1-v)
        if all(u.lo > 0 for u in tests(X, v, f, I(1))):
            count += 1
            continue
        if x.hi-x.lo < Q(1, 10**7):
            raise ArithmeticError(x.lo)
        mid = (x.lo+x.hi)/2
        todo.extend([I(x.lo, mid), I(mid, x.hi)])
    for i in range(128):
        X = I(Q(51*i, 6400), Q(51*(i+1), 6400))
        values = tests(X, I(0, Q(1, 10**8)), I(1), I(0, Q(1, 59)), True)
        if min(u.lo for u in values) <= 0:
            raise ArithmeticError(i)
    return count, 128


class Critical(unittest.TestCase):
    def test_certified(self):
        self.assertEqual(certify(), (25, 128))

    def test_radial_integral(self):
        end = log(10000.)
        def integrand(x):
            X = (x**4-1)/(1.e16-1)
            n = .5+3.5/x**4
            f = .6*x*(1-x**-4)**2
            return sqrt(.3*n/x/(1+(1-X)*f))
        direct = quad(integrand, 1, 10000, points=(2, 10, 100, 1000, 9999),
                      epsabs=1e-11, epsrel=1e-11)[0]
        self.assertAlmostEqual(direct, distance(end, end), places=10)

    def test_curvature(self):
        for end in (log(1.e4), log(1.e8), log(1.e12)):
            for t in (.01, 1., 3., end-.5, end-.0001, end):
                X, y, n, f, T, g = at(t, end)
                a = frame(t, end)
                r, rad, sl, mx, cr = [a[k] for k in ('r', 'radial', 'slice', 'mixed', 'circle')]
                self.assertLess(r*r*(1+f), 3.69)
                self.assertGreater(a['B'], 0.)
                self.assertAlmostEqual(sl-rad-mx, a['A'], places=11)
                self.assertAlmostEqual(-cr-2*mx, a['A']+2*a['B']/r**2, places=11)
                self.assertAlmostEqual(-2*rad-cr, a['A']+r*r*n*y*f/4, places=11)

    def test_boosted_trace(self):
        for end in (log(1.e4), log(1.e8), log(1.e12)):
            r = comparison(end)
            f = frame(end+log(.25+.75*exp(-4*end))/4, end)
            g2 = r['gamma']**2
            ky = g2*f['slice']+(g2-1)*f['radial']
            kz = (g2-1)*f['circle']-g2*f['mixed']
            self.assertAlmostEqual((f['radial']-ky-kz)/r['ric_uu'], 1, places=10)
        self.assertAlmostEqual(r['core_A'], -.869524584, delta=1.e-5)
        other = comparison(log(1.e10))
        self.assertAlmostEqual(other['scaled_ric']/r['scaled_ric'], 1., delta=3.e-5)


if __name__ == '__main__':
    print('Critical family certificates', certify())
    unittest.main()
