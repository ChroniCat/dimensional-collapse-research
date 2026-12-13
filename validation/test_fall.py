"""Check the radial Jacobi field by differencing a family of geodesics at fixed tau."""
import unittest
from math import cosh, exp, log, sqrt, tanh
from scipy.integrate import solve_ivp
import numpy as np

from experiments.fall import fall, level
from experiments.thick import excursion, factors


def independent(initial, times, eps):
    b0 = level(initial)['b']

    def path(delta):
        def rhs(tau, row):
            q, p = row
            b = exp(q)
            z = 1/sqrt(1+b*b)
            y, n, f, T, _, _ = factors(z)
            root = sqrt(1+b*b*(1+f))
            return [-root*tanh(p), root*(1-.5*y*sqrt(n*f/T))]
        sol = solve_ivp(rhs, [0., times[-1]], [log(b0)+delta, 0.],
                        method="RK45", t_eval=times, rtol=3e-13, atol=1e-14)
        if not sol.success:
            raise ArithmeticError(sol.message)
        return sol.y

    q, p = path(0.)
    diff = (path(eps)[0]-path(-eps)[0])/(2*eps)
    def jac(x):
        b = exp(x)
        z = 1/sqrt(1+b*b)
        return exp(excursion(z))*b/sqrt(1+b*b*(1+factors(z)[2]))
    return np.cosh(p)*np.array([jac(x) for x in q])/jac(q[0])*diff


class Fall(unittest.TestCase):
    def test_focusing(self):
        for radius in (.5, .9, .99):
            rows = list(fall(radius))
            self.assertLess(max(r["energy_error"] for r in rows), 2e-10)
            self.assertAlmostEqual(rows[-1]['radius'], .05, places=11)
            self.assertTrue(all(r['azimuthal'] > 0 and r['compact'] > 0 for r in rows))
            self.assertLess(rows[-1]['radial'], 0.)
            root, = fall(radius, events=True)
            self.assertLess(abs(root['radial']), 1e-10)
            self.assertGreater(root['compact'], .4)
            self.assertGreater(root['azimuthal'], .1)

    def test_congruence(self):
        rows = list(fall(.9, size=17))
        check = independent(.9, [row['tau'] for row in rows], .00005)
        np.testing.assert_allclose(check, [row['radial'] for row in rows], atol=3e-6, rtol=0.)

    def test_potential_barrier(self):
        from scipy.optimize import brentq
        g = lambda z: factors(z)[-1]
        z = brentq(g, .0001, .0002, xtol=1e-15)
        T, U = factors(z)[3:5]
        h = 1e-10
        vuu = -4*z*T*(g(z+h)-g(z-h))/(2*h)
        self.assertAlmostEqual(-3+vuu/(2*U), -3.94758477, places=6)
