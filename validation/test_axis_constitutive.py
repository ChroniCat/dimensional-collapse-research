"""Independent integral, covariance, stability and mass-scaling checks."""
from itertools import product
from math import exp, gamma, log, pi, sqrt
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.spatial.distance import pdist

from solver import axis_constitutive as model
from validation.audit_axis_constitutive import (gaussian_laplace_integral, kernel,
                                                radial_pair_integrals)


class AxisConstitutive(unittest.TestCase):
    def test_exact_slab_against_weighted_pair_integral(self):
        for p in (0., .5, 1., 1.5, 2., 2.5, 2.9):
            for h in (1., .1, 1e-4):
                E, g, gap = radial_pair_integrals(h, p)
                self.assertAlmostEqual(model.slab_energy(h, p)/E, 1., delta=2e-10)
                self.assertAlmostEqual(model.slope_over_width(log(h), p)/g, 1., delta=2e-10)
                if p < 2:
                    self.assertAlmostEqual(model.slab_plane_gap(h, p)/gap, 1., delta=2e-10)
        # These are limits of one kernel, not two discontinuous parameter cases.
        for h in (.07, .5, 1.):
            for endpoint in (0., 2.):
                for p in (endpoint+1e-9,) if endpoint == 0 else (2-1e-9, 2+1e-9):
                    self.assertAlmostEqual(model.slab_energy(h, p)/model.slab_energy(h, endpoint),
                                           1., delta=5e-9)

    def test_arbitrarily_thin_finite_sheet_is_not_a_minimum(self):
        for p in (0., .5, 1., 1.5):
            l, h, curvature = model.slab_equilibrium(p, 1000.)
            E, g, gap = radial_pair_integrals(h, p)
            self.assertLess(gap+1000*h*h/24, 0.)
            self.assertGreater(curvature, 0.)
            self.assertAlmostEqual(g/(-1000/12), 1., delta=3e-11)
            self.assertAlmostEqual(model.slab_plane_gap(h, p)/gap, 1., delta=3e-11)
            self.assertAlmostEqual(exp(l)/h, 1., places=13)
        # The logarithmic p=0 law keeps an exponentially tiny positive width.
        l, h, _ = model.slab_equilibrium(0., 1000.)
        self.assertLess(h, 1e-60)
        self.assertGreater(h, 0.)
        self.assertAlmostEqual(l, -1000/(2*pi)-5/12, places=11)
        self.assertLess(model.slab_plane_gap(h, 0.), 0.)
        for p in (0., .5, 2., 2.5):
            samples = [model.slope_over_width(l, p) for l in (-20., -5., -1., 0.)]
            self.assertTrue(all(a < b for a, b in zip(samples, samples[1:])))
            self.assertTrue(all(model.slope_log_derivative(l, p) > 0 for l in (-20., -1., 0.)))

    def test_sharp_l2_moment_constant(self):
        radius = sqrt(7.)
        amplitude = 15/(8*pi*7**1.5)
        density = lambda r: amplitude*(1-r*r/7)
        mass = 4*pi*quad(lambda r: r*r*density(r), 0, radius, epsabs=1e-13)[0]
        covariance = 4*pi/3*quad(lambda r: r**4*density(r), 0, radius, epsabs=1e-13)[0]
        norm = 4*pi*quad(lambda r: r*r*density(r)**2, 0, radius, epsabs=1e-13)[0]
        self.assertAlmostEqual(mass, 1., places=13)
        self.assertAlmostEqual(covariance, 1., places=13)
        self.assertAlmostEqual(norm, 15/(98*pi*sqrt(7)), places=14)
        self.assertAlmostEqual((4*pi)**1.5*norm, model.A3, places=13)

    def test_nonsymmetric_rotated_measure_obeys_gaussian_moment_bound(self):
        weights = np.array([.17, .31, .52])
        means = np.array([[-.7, .2, .1], [.5, -.3, .4], [.1, .4, -.6]])
        factors = [np.array([[.3, 0, 0], [.04, .2, 0], [.1, -.03, .08]]),
                   np.diag([.2, .4, .07]), np.diag([.5, .1, .03])]
        covariances = np.array([L@L.T for L in factors])
        rotation = np.linalg.qr(np.random.default_rng(807).normal(size=(3, 3)))[0]
        results = []
        for Q in (np.eye(3), rotation):
            m = means@Q.T
            C = np.array([Q@c@Q.T for c in covariances])
            center = weights@m
            Sigma = sum(w*(c+np.outer(a-center, a-center)) for w, a, c in zip(weights, m, C))
            values = []
            for t in (.01, .1, 1., 10., 100., 1e4):
                G = 0.
                for i, j in product(range(3), repeat=2):
                    B = np.eye(3)+2*t*(C[i]+C[j])
                    delta = m[i]-m[j]
                    G += weights[i]*weights[j]*exp(-t*delta@np.linalg.solve(B, delta))/sqrt(np.linalg.det(B))
                bound = model.A3/sqrt(np.linalg.det(np.eye(3)+4*t*Sigma))
                self.assertGreaterEqual(G+1e-15, bound)
                values.append(G)
            results.append(values)
        np.testing.assert_allclose(results[0], results[1], rtol=3e-13, atol=2e-16)

    def test_covariance_floor_with_independent_laplace_integral(self):
        for p in (2., 2.00001, 2.25, 2.5, 2.75):
            for s in (.03, .2, .5):
                calculated = model.gaussian_riesz_logwidth(p, log(s), 1.)
                independent = gaussian_laplace_integral(p, log(s), 1.)
                self.assertAlmostEqual(calculated/independent, 1., delta=2e-10)
            for energy in (1., 3., 10.):
                for R2 in (1., 4.):
                    l = model.explicit_log_floor(p, energy, R2)
                    improved = model.refined_log_floor(p, energy, R2)
                    self.assertLess(l, improved)
                    value = model.A3*gaussian_laplace_integral(p, improved, R2)
                    self.assertAlmostEqual(value/model.riesz_ceiling(p, energy), 1., delta=2e-9)
        # A log bound remains finite even if exp(log bound) underflows in binary64.
        self.assertLess(model.explicit_log_floor(2., 10., 4.), -1000.)
        for p in (2., 2.5, 2.75):
            for r in (.01, .2, .9, 1., 1.1, 10.):
                lower = r**(-p)/(p*(p+1))-1/p
                self.assertGreaterEqual(float(model.contact_value(r, p))+1e-12, lower)

    def test_fixed_mass_grid_matches_all_pairs_and_planarity(self):
        for d in (2, 3):
            n, side = 4, 2.
            coordinates = np.array(list(product(range(n), repeat=d)), dtype=float)*side/n
            N = len(coordinates)
            for p in (0., .5, 2., 4.):
                energy = 0.
                for i in range(N):
                    for j in range(i):
                        delta = abs(coordinates[i]-coordinates[j])
                        r = np.linalg.norm(np.minimum(delta, side-delta))
                        energy += kernel(float(r), p)/N**2
                self.assertAlmostEqual(model.periodic_grid_energy(d, n, p), energy, delta=2e-13)
        points = np.column_stack([coordinates[:16, :2], np.zeros(16)])
        # Use distinct, exactly planar nonperiodic sites to isolate finite-N logic.
        points = np.array([(x, y, 0.) for x in (0., .2, .4, .6) for y in (0., .2, .4, .6)])
        self.assertEqual(np.linalg.eigvalsh(np.cov(points.T, bias=True))[0], 0.)
        for p in (0., 2., 12.):
            energy = sum(kernel(float(r), p) for r in pdist(points))/len(points)**2
            self.assertTrue(np.isfinite(energy))
            self.assertGreater(energy, 0.)

    def test_model_domains_are_explicit(self):
        for h, p in ((0., 1.), (1., 3.), (1.01, 1.), (.5, -1.)):
            with self.assertRaises(ValueError):
                model.slab_energy(h, p)
        with self.assertRaises(ValueError):
            model.slab_plane_gap(.1, 2.)
        with self.assertRaises(ValueError):
            model.explicit_log_floor(1.9, 1., 1.)
        with self.assertRaises(ValueError):
            model.slab_equilibrium(2.5, 1.)
        with self.assertRaises(ValueError):
            model.uniform_grid_continuum_energy(3, 3.)


if __name__ == '__main__':
    unittest.main()
