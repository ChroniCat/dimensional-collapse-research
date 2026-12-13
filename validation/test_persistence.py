"""Numerical cross-checks of the finite-window argument in M4-persistence."""
from math import asin, ceil, cos, exp, pi, sin, sqrt
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from solver.axis import beam


def window(a, end, length):
    d = length/ceil(2*a*length/pi)
    delta = a*d/13
    return exp(-a*end)*sin(delta), 6/(13*cos(2*delta))


class Persistence(unittest.TestCase):
    def test_axis_double_focus(self):
        a = sqrt(3/.19-2)
        width, t = .1, pi/2
        b, ratio = window(a, t+width/2, width)
        self.assertAlmostEqual(b, .00006948413996876645)
        self.assertLess(2*asin(b)/width, ratio)
        values = []
        for h in (-.05, 0., .05):
            r = beam(t+h)
            values.append(r['X']*r['Y']*r['Z'])
            self.assertAlmostEqual(min(abs(r[k]) for k in 'XYZ'), abs(sin(h)))
        self.assertEqual(values[1], 0)
        self.assertGreater(values[0]*values[2], 0)

    def test_triple_phase(self):
        # K = -I gives X = cos(t) I, V = -sin(t) I, U = -exp(2it) I.
        b, ratio = window(1., 3*pi, 3*pi)
        self.assertLess(6*asin(b), ratio*3*pi)
        for t in (0., .6, pi/2, pi, 5*pi/2):
            y = (-sin(t)-1j*cos(t))*np.eye(3)
            np.testing.assert_allclose(y.conj()@np.linalg.inv(y),
                                       -np.exp(2j*t)*np.eye(3), atol=1e-13)
        self.assertLessEqual(ratio, .476)

    def test_resolution_windows(self):
        for percent in range(1, 21):
            e = percent/100
            A, B = asin(e), asin(e*sqrt(.19/(1-.81*e*e)))
            for side in (-1, 1):
                for offset, key in ((A, 'X'), (B, 'Z')):
                    r = beam(pi/2+side*offset)
                    self.assertAlmostEqual(abs(r[key]), e, places=13)
                for offset, n in ((0., 1), ((A+B)/2, 2), (1.09*A, 3)):
                    r = beam(pi/2+side*offset)
                    self.assertEqual(sum(abs(r[k]) > e for k in 'XYZ'), n)

    def test_rotating_tidal_directions(self):
        # Off-axis example with symmetric but noncommuting coefficients.
        a, T, width = 1., 4., 2.8
        def tidal(t):
            c, s = cos(1.3*t), sin(1.3*t)
            R = np.array([[c,-s,0], [s,c,0], [0,0,1]])
            return R@np.diag([-1., .45, -.6])@R.T

        def ode(t, state):
            X, V = state.reshape(2,3,3)
            return np.array([a*V, tidal(t)@X/a]).ravel()

        k0, k1 = tidal(0), tidal(1)
        self.assertGreater(np.linalg.norm(k0@k1-k1@k0), .1)
        times = np.linspace(T-width, T, 301)
        initial = np.array([np.eye(3), np.zeros((3,3))]).ravel()
        sol = solve_ivp(ode, (0,T), initial, method='DOP853', rtol=2e-12, atol=1e-14, t_eval=times)
        self.assertTrue(sol.success)
        X, V = sol.y.T.reshape(-1,2,3,3).transpose(1,0,2,3)
        Y, Z = V-1j*X, V+1j*X
        U = Z@np.linalg.inv(Y)
        adj = lambda z: z.conj().swapaxes(-2,-1)
        np.testing.assert_allclose(adj(U)@U, np.broadcast_to(np.eye(3), U.shape), atol=2e-11)
        self.assertGreater(np.linalg.svd(Y, compute_uv=False).min(), exp(-a*T))
        # Verify the generator through the actual time derivative of U.
        K = np.array([tidal(t) for t in times])
        dY, dZ = K@X/a-1j*a*V, K@X/a+1j*a*V
        dU = (dZ-U@dY)@np.linalg.inv(Y)
        lhs = adj(Y)@adj(U)@dU@Y/(2j)
        rhs = a*adj(V)@V-adj(X)@K@X/a
        np.testing.assert_allclose(lhs, rhs, atol=2e-10)
        angles = np.angle(np.linalg.eigvals(U))/2
        scale = np.linalg.svd(X, compute_uv=False)[:, -1]
        self.assertTrue(np.all(np.min(abs(np.sin(angles)), axis=1) <= exp(a*T)*scale+1e-10))
        b, ratio = window(a, T, width)
        self.assertLess(np.mean(scale <= b), ratio)
        self.assertLess(np.min(np.linalg.det(X)), 0.)
        self.assertGreater(np.max(np.linalg.det(X)), 0.)
