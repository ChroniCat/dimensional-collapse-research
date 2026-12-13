"""Independent oscillator, radial operator, heat kernel and pressure checks."""
from fractions import Fraction as Q
from math import cosh, exp, expm1, factorial, hypot, log, pi, sqrt
import unittest

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import zeta

from solver import normal
from solver.wall_modes import level
from solver.window import (equator, window_sum, log_contrast, wall_floor, core_floor,
                           surface, pressure)


class Window(unittest.TestCase):
    def test_equator_ode(self):
        # Continue backwards from future infinity and separately from a regular cap.
        for k in (.125, .5, 1., 3.):
            for l in (0, 1, 2, 11):
                def out(t, y):
                    return (y[1], -(k*k+(l*l-.25)/cosh(t)**2)*y[0])
                def cap(a, p):
                    return l*l+(k*k+.25)/cosh(a)**2-p*p
                opts = dict(rtol=3e-12, atol=1e-14, method="DOP853", max_step=.2)
                v = solve_ivp(out, (22., 0.), (1/sqrt(2*k), -1j*sqrt(k/2)), **opts)
                p = solve_ivp(cap, (-22., 0.), [float(l)], **opts)
                self.assertTrue(v.success and p.success)
                E, O, gap = equator(k, l)
                self.assertAlmostEqual(E, .5/p.y[0, -1], delta=1e-10)
                self.assertAlmostEqual(O, abs(v.y[0, -1])**2, delta=1e-10)
                self.assertAlmostEqual(abs(v.y[1, -1])**2, O*p.y[0, -1]**2, delta=1e-9)

    def test_window_tails(self):
        for k in (.1, 1., 5.):
            for sigma in (.01, .05, .2):
                result = window_sum(k, sigma, int(2/sigma))
                direct = sum((2 if l else 1)*exp(-(l*sigma)**2)*equator(k, l)[0]
                             for l in range(int(8/sigma)+1))
                self.assertTrue(0 < direct-result['euclidean'] < result['tail'])
            self.assertAlmostEqual(window_sum(k, 1/4096)['euclidean']-
                                   window_sum(k, 1/1024)['euclidean'], log(4), delta=.0002)

    def test_optical_operator(self):
        # Use q=log b to finite-difference (b/r)_tt/(b/r), dt=ds/r².
        def values(q):
            b = exp(q)
            z = 1/hypot(1., b)
            f = normal.geo(z)[2]
            r = normal.radius(z)
            return b/r, r*r*sqrt(1+b*b*(1+f))/b
        for b in (.2, level('normal', .05), 1., 20., 500.):
            h = .0004
            m2, m1, p, p1, p2 = [np.array(values(log(b)+j*h)) for j in (-2,-1,0,1,2)]
            du = (m2-8*m1+8*p1-p2)/(12*h)
            ddu = (-m2+16*m1-30*p+16*p1-p2)/(12*h*h)
            numerical = p[1]*(p[1]*ddu[0]+du[1]*du[0])/p[0]
            z = 1/hypot(1., b)
            y, n, f, T, *_ = normal.geo(z)
            W1 = normal.potential(z)[1]
            c = normal.CIRCLE
            pot = 1+f-n*y*f/2-c*W1/2+c*sqrt(n*f*T)-c*c*y*n*f/4
            self.assertAlmostEqual(numerical/normal.radius(z)**4, pot, delta=2e-6)

    def test_thermal_moment_and_sign(self):
        # Derivative of the image sum is negative for the compact direction.
        for length in (.7, 1., 2.):
            for w in (.12, 4.):
                dt = .001
                def images(t):
                    return sum(exp(-w*abs(n*length+t))/(2*w)
                               for n in range(-700, 701) if n)
                ans = -(-images(-2*dt)+16*images(-dt)-30*images(0)
                        +16*images(dt)-images(2*dt))/(12*dt*dt)
                self.assertAlmostEqual(ans, -w/expm1(length*w), delta=3e-7)
        moment = quad(lambda x: x**3/expm1(x), 0., 60., epsabs=1e-13)[0]/(2*pi*pi)
        self.assertAlmostEqual(moment, pi*pi/30, places=12)
        # Sum the flat-space image derivatives independently.
        self.assertAlmostEqual(4*zeta(4)/pi**2, moment*4/3, places=12)

    def test_partial_kernels(self):
        for t in (.05, .4, .75):
            a = 3.
            n = np.arange(1, 128)
            factor = 2/a*np.sum((n*pi/a)**2*np.exp(-t*(n*pi/a)**2))/(4*pi)
            x = a*a/t
            self.assertGreaterEqual(factor*(4*pi*t)**1.5+1.e-13,
                                    1-4*x*exp(-x)*(1+exp(-x))/(1-exp(-x))**3)
            eta = t*exp(.1)/128**2
            j = np.arange(30000)
            eig = j*(j+1)
            weights = (2*j+1)*np.exp(-eta*eig)
            self.assertGreater(weights.sum()*eta, 1-sqrt(pi*eta)/2)
            self.assertGreater(np.dot(eig, weights)*eta**2, 1-1.25*sqrt(pi*eta))

    def test_rational_wall_floor(self):
        lo, hi = Q(314,100), Q(22,7)
        # e^.05 <= 1/.95, similarly for other positive exponents.
        self.assertGreater(Q(32,100)*Q(95,100), Q(3,10))
        r = Q(52,1000)
        self.assertLess(Q(1,20)/Q(975,1000), r)
        self.assertLess(40**2*r**4*(61+Q(100,9)), 1)
        self.assertLess(122*r**4+r*r, Q(4,1000))
        self.assertLess((hi/48)**3, (lo**2/30-Q(311,1000))**2)
        self.assertLess(hi*Q(3,4)*Q(10,9)/128**2, Q(13,1000)**2)
        e = sum(Q(16,3)**j/factorial(j) for j in range(18))
        self.assertGreater((1-2/e)*Q(997,1000), Q(987,1000))
        self.assertGreater(Q(311,1000)*Q(987,1000)*
                           (Q(9,10)*Q(993,1000)+Q(8,10)*Q(983,1000)/3), Q(35,100))
        self.assertGreater(sum(wall_floor()), .35)
        self.assertGreater(surface(1/8)['pressure_floor'], 147000)

    def test_small_circle(self):
        self.assertAlmostEqual(log_contrast(1e4, .5), 3.367981948269, places=10)
        for case in ("family", "critical"):
            for x in (1e4, 1e8, 1e12):
                p = pressure(case, x, .125)
                self.assertTrue(.3 < p['theta_floor'] < pi*pi/30)
            if case == "critical":
                self.assertAlmostEqual(p['classical'], .869524584, delta=1e-6)
        with self.assertRaises(ValueError):
            core_floor(10., 1e6, .9)
        with self.assertRaises(ValueError):
            window_sum(1., 0.)
        with self.assertRaises(ValueError):
            equator(.5, .5)


if __name__ == "__main__":
    unittest.main()
