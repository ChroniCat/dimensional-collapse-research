"""Check the four-dimensional cap, through-axis fall and scalar harmonics."""
from math import atanh, cos, cosh, pi, sin, sinh, sqrt, tanh
import unittest

import numpy as np
from scipy.integrate import quad, solve_ivp
from solver.axis import beam, orbit, probe, source


def derivatives(fun, x, h=.0004):
    l2, l, a, r, r2 = (np.asarray(fun(x+j*h)) for j in range(-2, 3))
    return a, (l2-8*l+8*r-r2)/(12*h), (-l2+16*l-30*a+16*r-r2)/(12*h**2)


class Axis(unittest.TestCase):
    def test_field_equations(self):
        for scale in (.8, 1., 2.):
            def fn(x):
                row = source(x, scale)
                return [row[k] for k in ('L', 'r', 'w', 'A', 'B')]
            for p in (.04, .3, .7, 1.5, 3.):
                v, d, dd = derivatives(fn, p)
                L, r, w, A, B = v
                h, k = d[0]/L, d[1]/r
                a, b = dd[0]/L, dd[1]/r
                self.assertAlmostEqual(1/L**2-a-h*h-h*k, A, delta=2e-7)
                self.assertAlmostEqual(-2*a-b, A+2*d[2]**2, delta=2e-7)
                self.assertAlmostEqual(-b-2*h*k, A+2*B/r**2, delta=2e-7)
                self.assertAlmostEqual(2*(dd[2]+(2*h+k)*d[2]), (d[3]+d[4]/r**2)/d[2],
                                       delta=2e-7)
            r = source(1e-7, scale)
            self.assertAlmostEqual(r['B']/r['w']**2, 1., places=11)
            self.assertAlmostEqual(r['r']/1.e-7, 1., places=11)

    def test_geodesics(self):
        # Independent second-order integration. Signed proper radius for j=0.
        for ri, vel in ((.5, 0.), (.9, 0.), (.9, .001), (.9, -.25), (.9, .7)):
            j = ri*vel/sqrt(1-vel*vel)
            energy = 1/sqrt((1-ri*ri)*(1-vel*vel))
            def rhs(t, state):
                p, dp, tau, theta = state
                a = -energy**2*tanh(p)/cosh(p)**2
                if j:
                    a += j**2/(tanh(p)**3*cosh(p)**2)
                return [dp, a, energy/cosh(p)**2, j/tanh(p)**2 if j else 0.]
            last = pi/sqrt(1+j*j)
            sol = solve_ivp(rhs, (0., last), [atanh(ri), 0., 0., 0.],
                            method='DOP853', rtol=2e-12, atol=1e-14, t_eval=np.linspace(0,last,51))
            self.assertTrue(sol.success)
            for t, (rho, dp, tau, theta) in zip(sol.t, sol.y.T):
                f = orbit(t, ri, vel)
                self.assertAlmostEqual(f['tau'], tau, delta=5e-9)
                self.assertAlmostEqual(f['xi'], sinh(rho)*cos(theta), delta=5e-9)
                self.assertAlmostEqual(f['eta'], sinh(rho)*sin(theta), delta=5e-9)
            self.assertAlmostEqual(tanh(abs(sol.y[0,25])), abs(vel)*sqrt(1-ri**2), delta=2e-10)

    def test_return_time_branch(self):
        for ri, vel in ((.5, .1), (.99, .01), (.99, .25), (.9, -.4)):
            om = sqrt(1+(ri*vel)**2/(1-vel*vel))
            times = [orbit(i*pi/(20*om), ri, vel, 1.3)['tau'] for i in range(21)]
            self.assertTrue(all(a < b for a, b in zip(times, times[1:])))
            self.assertAlmostEqual(times[-1], pi/1.3, places=13)

    def test_jacobi(self):
        for ri in (.2, .9):
            for t in (0, .6, pi/2, 2.7, pi):
                keys = ('X','Y','Z','VX','VY','VZ')
                def fields(x):
                    f = beam(x, ri, 1.3)
                    return [f[k] for k in keys]
                row = beam(t, ri, 1.3)
                # At the boundary use the Wronskian via the IVP below.
                if 0 < t < pi:
                    v, d, dd = derivatives(fields, t)
                    np.testing.assert_allclose(v[:3]*d[3:]-d[:3]*v[3:], 1., atol=2e-9)
                    np.testing.assert_allclose(dd, v*[row['K'+k] for k in 'xyzxyz'], atol=3e-7)
                if t == 0:
                    np.testing.assert_allclose(fields(t), [1,1,1,0,0,0])
                if t == pi/2:
                    self.assertEqual(row['X'], 0.)
                    self.assertEqual(row['Z'], 0.)
                    self.assertGreater(row['VZ'], 0.)
            def rhs(t, a):
                vals = beam(t, ri, 1.3)
                return np.r_[a[6:], a[:6]*[vals['K'+k] for k in 'xyzxyz']]
            sol = solve_ivp(rhs, (0.,pi), np.r_[np.ones(3),np.zeros(6),np.ones(3)],
                            method='DOP853', rtol=2e-12, atol=1e-13)
            np.testing.assert_allclose(sol.y[:6,-1],fields(pi),atol=3e-10)

    def test_modes(self):
        for j in (0, 1, 3):
            for n in (0, 1, 3):
                for m in (0., 1.):
                    for p in (.1, .8, 1.5):
                        def f(x):
                            return probe(tanh(x), j, n, m, 1.2)[1]
                        val, d, dd = derivatives(f, p, .0002)
                        ev = probe(tanh(p), j, n, m, 1.2)[0]
                        a = -dd-(2*tanh(p)+1/(sinh(p)*cosh(p)))*d
                        a += (m*m+j*j/tanh(p)**2-ev/(1.2*cosh(p))**2)*val
                        self.assertLess(abs(a), 1.e-6)
                    if n:
                        inner = quad(lambda x: x*probe(x,j,n,m)[1]*probe(x,j,0,m)[1]/(1-x*x),
                                     0.,1.,epsabs=2e-12)[0]
                        self.assertAlmostEqual(inner, 0., delta=3e-11)
