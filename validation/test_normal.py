"""Checks that do not rely on plotting or on an assumed stable matter source."""
from math import exp, sqrt
import unittest
import numpy as np
from scipy.integrate import quad

from experiments.normal import check
from solver.normal import (CIRCLE as c, ORTHO as d, field, potential, reconstructed,
                           geo, tangent, vacuum)
from validation.normal_proof import proof


class Normal(unittest.TestCase):
    def test_continuous(self):
        count, lower = proof()
        self.assertTrue(count > 0 and 3 < lower < -c*field(1.))

    def test_direct_4d(self):
        for z in (3e-5, .0003, .03, .8, .99):
            for h in (.002, .001):
                residuals = check(z, h)
                for k in ('radial', 'slice', 'circle', 'scalar'):
                    self.assertLess(residuals[k], 1e-8)

    def test_normal_mass(self):
        # V(u,w) recovered from functions of w alone. Vary perpendicular
        # to the solution using w as the chart, without differentiating W.
        for z in (.0001, .01, .2, .7, .95):
            u0, w0, A, B = reconstructed(z)
            W, W1, W2, beta, mass = potential(z)
            def pair(j):
                u, w, a, b = reconstructed(z*exp(j*.00015))
                delta = (w-w0)/c
                U = u0-d*delta
                return [delta, a*exp(-2*U)+b*exp(-4*U)]
            xx, V = np.array([pair(j) for j in (-2, -1, 0, 1, 2)]).T
            a, b, second, *_ = np.polynomial.polynomial.polyfit(xx, V, 4)
            self.assertAlmostEqual(W, a, delta=1e-10)
            self.assertLess(abs(b), 1e-6)
            self.assertLess(abs(second/mass-1), 3e-5)

    def test_tangent(self):
        # H and h are recovered directly from the Rayleigh weight in q.
        def values(q):
            b = exp(q)
            z = 1/sqrt(1+b*b)
            y, n, f, T, g, nq = geo(z)
            lp, h, dh, G, margin = tangent(z)
            return np.log(4*sqrt(G)/(b*y*n*f)), h, lp, dh, G, margin
        for q in (-2., -.4, 1., 4., 9., 12.):
            L, h, lp, dh, G, margin = values(q)
            eps = 1.e-5
            l = values(q-eps)
            r = values(q+eps)
            self.assertAlmostEqual(lp, (r[0]-l[0])/(2*eps), delta=2e-8)
            self.assertAlmostEqual(-dh, (r[1]-l[1])/(2*eps), delta=2e-8)
            self.assertGreater(margin, 0.)
        # Integrated square identity on a compactly supported trial.
        def term(q, square):
            L, h, lp, dh, G, margin = values(q)
            v, p = (q+2)*(4-q), 2-2*q
            return exp(L)*((p-h*v)**2+margin*v*v/G if square else p*p-2.25*v*v/G)
        a, b = [quad(term, -2., 4., args=(k,))[0] for k in (True, False)]
        self.assertAlmostEqual(a/b, 1., places=10)

    def test_asymptotic_kk(self):
        # Separately impose the zz, az, ab trace and trace-free equations
        # on each eigenvector in axial gauge. Units set external AdS radius=1.
        beta = 4*c/d
        for radius in (1., 1/8):
            for n in range(1, 11):
                k = n/radius
                t = k*k
                values, vectors = np.linalg.eigh(vacuum(n, radius))
                self.assertEqual(bool(values[0] < -1), radius == 1 and n <= 6)
                for mass, (v, amp) in zip(values, vectors.T):
                    U = amp*sqrt(t+1)
                    a = 2*U/(t+1)
                    b = a/t
                    trace = 3*a+b*mass
                    self.assertAlmostEqual(t*trace/2, beta*v+4*U, places=9)
                    self.assertAlmostEqual(a+b, 2*U/t, places=9)
                    self.assertAlmostEqual((t+4-mass)*a/2, -beta*v, places=9)
                    self.assertAlmostEqual(t*b, a, places=9)
                    self.assertAlmostEqual((mass-t)*U, t*(beta*v+trace/2), places=9)
                    self.assertAlmostEqual((mass-t-4*c*c/d**2)*v, beta*U, places=9)
        np.testing.assert_allclose(np.linalg.eigvalsh(vacuum(0, 1.)), [0., 4/d**2], atol=1e-12)

    def test_anisotropic_source(self):
        self.assertEqual(potential(0.)[:3], (-1., 0., 0.))
        np.testing.assert_allclose(reconstructed(0.), (0., 0., -2., 1.))
        with self.assertRaises(ValueError):
            field(-1.)
