"""Continuous certificates plus independent Einstein and radion equation checks."""
import unittest
from math import sqrt, exp

import numpy as np
from scipy.integrate import solve_ivp

from experiments.thick import factors, excursion, interior, inside_scale, exterior
from validation.thick_proof import certificates, contrast_lower


def derivative(f, x, h):
    return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)


class Thick(unittest.TestCase):
    def test_exact(self):
        self.assertEqual(certificates(), (11, 26, 5))
        self.assertGreater(contrast_lower(), 3)

    def test_exterior(self):
        def data(b):
            z = 1/sqrt(1+b*b)
            row = exterior(z)
            return np.array([sqrt(1+b*b*row['F']), row['u'], row['V']])
        def gradient(b):
            return data(b)[0]*derivative(data, b, b*.0003)[1]
        for b in (.1, .4, 1., 10., 100., 1e4):
            bp, u, V = data(b)
            d1, du, dV = derivative(data, b, b*.0004)
            up = gradient(b)
            upp = bp*derivative(gradient, b, b*.0005)
            self.assertAlmostEqual((bp*bp-1)/b**2, up**2-V, delta=1e-7)
            self.assertAlmostEqual(bp*d1/b, -up**2-V, delta=1e-7)
            self.assertAlmostEqual(upp+2*bp/b*up, .5*dV/du, delta=2e-5)
            self.assertGreaterEqual(-2*V-abs(dV/du), 0.)

    def test_interior_independent_integration(self):
        # Evolve through maximum a without the square-root first integral.
        def rhs(t, state):
            a, v, u = state
            z = 1/sqrt(1-a*a)
            y, n, f, T, U, g = factors(z)
            return [v, -a*(1+f+.5*a*a*z*z*n*f), -.5*a*z*sqrt(n*f)]
        rows = interior()
        times = [r['t3'] for r in rows]
        sol = solve_ivp(rhs, (0., times[-1]), [0., 1., -excursion(1.)], t_eval=times,
                        method="DOP853", atol=1e-14, rtol=1e-12)
        np.testing.assert_allclose(sol.y[0], [r["a"] for r in rows], atol=1e-11)
        np.testing.assert_allclose(sol.y[2], [r["u"] for r in rows], atol=1e-11)
        self.assertAlmostEqual(sol.y[1, -1], -1., places=10)
        self.assertAlmostEqual(sol.y[0, 32], inside_scale(), places=11)
        self.assertLess(rows[32]["u_t"], -.5)
        self.assertLess(exp(-excursion(1.)), .05)

    def test_interior_scalar(self):
        rows = interior(1025)
        h = rows[1]['v']
        def diff(key, i):
            return sum(c*rows[i+j][key] for c, j in zip([1, -8, 8, -1], [-2, -1, 1, 2]))/(12*h)
        for i in (24, 130, 374, 512, 640, 890, 1000):
            r = rows[i]
            dt = diff("t3", i)
            H = diff("a", i)/(dt*r['a'])
            V_u = diff("V", i)/(dt*r['u_t'])
            self.assertAlmostEqual(diff("u_t", i)/dt+2*H*r["u_t"], -.5*V_u, delta=3e-7)
            self.assertAlmostEqual(H**2-1/r["a"]**2, r["u_t"]**2+r["V"], delta=4e-7)


if __name__ == '__main__':
    unittest.main()
