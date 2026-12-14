"""Independent normalizations, pressure, derivatives, and truncation checks."""
from math import exp, pi, sqrt
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import kv

from solver.casimir_stabilization import A, C, CasimirModel, kernel, tail_bounds
from validation.audit_casimir_stabilization import (
    positive_potential, reference_kernel, reference_vacuum,
)


class CasimirStabilization(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = [CasimirModel(bosons=b) for b in (1., 1.02, 1.2)]

    def test_massless_coefficient_and_continuum_representation(self):
        # Independently integrate the massless Bose pressure. Rotating the
        # Euclidean circle turns this into minus the periodic scalar Casimir.
        pressure = quad(lambda x: x**3*exp(-x)/(-np.expm1(-x)),
                        0, np.inf, epsabs=1e-12, epsrel=1e-12)[0]/(6*pi*pi)
        self.assertAlmostEqual(pressure, pi*pi/90, delta=2e-15)
        radius = 1.7
        self.assertAlmostEqual(pressure/(2*pi*radius)**4,
                               1/(1440*pi*pi*radius**4), delta=1e-19)
        for z in (.07, .3, 1., 2.5, 6., 15.):
            row = kernel(z)
            H, J, Jp = reference_kernel(z)
            np.testing.assert_allclose([row['H'], row['J'], row['J_prime']],
                                       [H, J, Jp], atol=2e-14, rtol=2e-12)
        self.assertLess(abs(kernel(.001)['H']-1), 5e-7)

    def test_kernel_derivatives_and_global_hierarchy(self):
        for z in np.geomspace(.06, 30., 30):
            row = kernel(z)
            self.assertTrue(0 < row['H'] < row['J'] < row['L'] < 1)
            self.assertLess(row['J_prime'], 0)
            self.assertLess(row['L_prime'], 0)
            step = 2e-4*z
            neighbours = [kernel(z+j*step) for j in (-2, -1, 1, 2)]
            for name, derivative in [('H', 'H_prime'), ('J', 'J_prime'), ('L', 'L_prime')]:
                finite = (neighbours[0][name]-8*neighbours[1][name]
                          +8*neighbours[2][name]-neighbours[3][name])/(12*step)
                self.assertLess(abs(finite-row[derivative]), 5e-11*(1+abs(finite)))

    def test_original_four_dimensional_stress_and_global_shape(self):
        for model in self.models:
            z, lam = reference_vacuum(model.bosons, model.fermions)
            self.assertLess(abs(z-model.z_star), 1e-11)
            self.assertLess(abs(lam-model.lambda4), 1e-13)
            r, rp, _ = model.density(z)
            # p_parallel=-rho; p_circle=-rho-z*d rho/dz.
            np.testing.assert_allclose([lam+r, -(lam+r), -(lam+r)-z*rp],
                                       0, atol=2e-15)
            for u in np.linspace(-1.8, 3, 121):
                U, force, _ = model.potential(u)
                self.assertGreaterEqual(U, 0)
                if u < 0:
                    self.assertLess(force, 0)
                elif 0 < u < model.barrier_u:
                    self.assertGreater(force, 0)
                elif u > model.barrier_u:
                    self.assertLess(force, 0)
            self.assertEqual(model.potential(0)[0], 0)
            self.assertEqual(model.potential(0)[1], 0)
            self.assertGreater(model.potential(0)[2], 0)
            self.assertLess(abs(model.potential(model.barrier_u)[1]), 1e-16)
            self.assertLess(model.potential(model.barrier_u)[2], 0)
            self.assertLess(model.potential(25)[0], 1e-23)

    def test_canonical_radion_mass_and_rate_normalization(self):
        M4, m, copies = 7., .03, 100
        model = self.models[1]
        Rstar = model.radius_m/m
        M3 = 2*pi*Rstar*M4*M4
        # V(phi)=2*pi*Rstar*N*m^4 U(phi/sqrt(2*M3)).
        dphi = sqrt(2*M3)*1e-4
        Vplus = 2*pi*Rstar*copies*m**4*model.potential(dphi/sqrt(2*M3))[0]
        Vminus = 2*pi*Rstar*copies*m**4*model.potential(-dphi/sqrt(2*M3))[0]
        mass2_direct = (Vplus+Vminus)/dphi**2
        mass2 = copies*m**4/M4**2*model.radion_mass2
        self.assertLess(abs(mass2_direct/mass2-1), 2e-7)
        u, v, h = 1.3, -.2, .3
        rate = sqrt(copies)*m*m/M4
        R = Rstar*exp(u)
        Hcircle = exp(u)*rate*v
        Hplane = exp(u)*rate*(h-v)
        rates = model.adiabatic(u, v, h, mass_over_planck=m/M4, copies=copies)
        np.testing.assert_allclose(list(rates.values()),
                                   [R*abs(Hcircle), R*abs(Hplane)], rtol=3e-15)

    def test_force_curvature_and_near_minimum_cancellation_control(self):
        for model in self.models:
            for u in (-.7, -.09, -.02, -.0199, -.005, -1e-8, 0., 1e-8, .005, .0199, .02, .2, 1.1):
                observed = model.potential(u)
                if abs(u) < .02:
                    expected = positive_potential(u, model.z_star, model.fermions, degree=8)
                    np.testing.assert_allclose(observed, expected, atol=1e-28, rtol=2e-10)
                if abs(u) >= .02:
                    step = 3e-5
                    neighbours = [model.potential(u+j*step) for j in (-2, -1, 1, 2)]
                    for order in (0, 1):
                        finite = (neighbours[0][order]-8*neighbours[1][order]
                                  +8*neighbours[2][order]-neighbours[3][order])/(12*step)
                        self.assertLess(abs(finite-observed[order+1]), 5e-10*(1+abs(finite)))

    def test_analytic_bessel_tail_against_retained_omitted_terms(self):
        # Deliberately short sums keep omitted tails above rounding noise.
        for z, count in ((.1, 20), (.4, 8), (1., 4), (2.4, 2), (5., 1)):
            n = np.arange(count+1, count+1001, dtype=float)
            actual_H = C*z*z*np.sum(kv(2, n*z)/n**2)
            actual_J = actual_H+C*z**3/4*np.sum(kv(1, n*z)/n)
            bound = tail_bounds(z, count)
            self.assertTrue(0 < actual_H < bound['H'])
            self.assertTrue(0 < actual_J < bound['J'])
        for model in self.models:
            row = kernel(model.z_star)
            bound = tail_bounds(model.z_star, row['terms'])
            self.assertLess(bound['H'], 1e-20)
            self.assertLess(bound['J'], 1e-19)

    def test_physical_species_threshold_and_domain(self):
        # N scalar/Majorana pairs plus two gravitons require N>2.
        for b, f in ((2., 2.), (3., 2.), (0., 2.), (1., 0.), (np.nan, 2.)):
            with self.assertRaises(ValueError):
                CasimirModel(bosons=b, fermions=f)
        for z in (0., -1., np.inf, np.nan):
            with self.assertRaises(ValueError):
                kernel(z)
        for u in (-9., 200., np.inf, np.nan):
            with self.assertRaises(ValueError):
                self.models[1].potential(u)


if __name__ == '__main__':
    unittest.main()
