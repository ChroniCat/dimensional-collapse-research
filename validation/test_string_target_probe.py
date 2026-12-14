"""Target-space Clifford, lattice, propagator and dilaton-measure controls."""
from fractions import Fraction
from itertools import product
from math import exp, factorial, gamma, log, pi, sin, sqrt
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import j0

from solver import string_target_probe as tp


def clifford(dimension):
    identity = np.eye(2)
    paulis = (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
              np.diag([1, -1]))
    matrices = []
    for j in range(4):
        for sigma in paulis[:2]:
            factors = [paulis[2]]*j+[sigma]+[identity]*(3-j)
            matrix = factors[0]
            for factor in factors[1:]:
                matrix = np.kron(matrix, factor)
            matrices.append(matrix)
    if dimension == 9:
        matrix = paulis[2]
        for _ in range(3):
            matrix = np.kron(matrix, paulis[2])
        matrices.append(matrix)
    return matrices


class StringTargetProbe(unittest.TestCase):
    def test_target_dirac_square_is_the_spatial_laplacian(self):
        for dimension in (8, 9):
            matrices = clifford(dimension)
            momentum = np.linspace(-.7, 1.3, dimension)
            operator = sum(p*A for p, A in zip(momentum, matrices))
            np.testing.assert_allclose(operator@operator,
                                       np.dot(momentum, momentum)*np.eye(16), atol=4e-15)

    def test_heat_kernel_against_direct_lattice_and_log_derivative(self):
        for a in np.geomspace(.025, 50, 30):
            ns = np.arange(-500, 501, dtype=float)
            terms = np.exp(-a*ns*ns)
            theta = float(terms.sum())
            moment = float(np.dot(ns*ns, terms))/theta
            for d in (2, 3):
                row = tp.heat_probe(d, 16*a)
                reference = (4*pi*16*a)**(-d/2)*theta**6
                self.assertAlmostEqual(row['heat_per_large_volume']/reference, 1., delta=4e-14)
                self.assertLess(abs(row['dimension_excess']-12*a*moment), 2e-14)
                step = 1e-4
                values = [log(tp.heat_probe(d, 16*a*exp(j*step))['heat_per_large_volume'])
                          for j in (-2, -1, 1, 2)]
                direct = -2*(values[0]-8*values[1]+8*values[2]-values[3])/(12*step)
                self.assertLess(abs(direct-row['spectral_dimension']), 8e-10)
                self.assertLessEqual(row['relative_kk_heat'], row['relative_heat_bound']*(1+1e-13))
                self.assertLessEqual(row['dimension_excess'], row['dimension_excess_bound']*(1+1e-13))

    def test_exact_endpoint_certificate_and_dimension_difference(self):
        cert = tp.certificate()
        polynomial = Fraction(1)
        for k in range(37, 0, -1):
            polynomial = 1+Fraction(20, k)*polynomial
        self.assertEqual(polynomial, cert['exponential_lower'])
        self.assertGreater(polynomial, 485000000)
        self.assertLess(cert['dimension_excess_upper'], Fraction(1, 10**6))
        self.assertLess(cert['relative_heat_upper'], Fraction(25, 10**9))
        for sigma in (320., 400., 1000.):
            initial, final = tp.heat_probe(3, sigma), tp.heat_probe(2, sigma)
            self.assertEqual(initial['dimension_excess'], final['dimension_excess'])
            self.assertLess(abs(initial['spectral_dimension']-final['spectral_dimension']-1), 5e-16)
            self.assertLess(final['dimension_excess'], 1e-6)
            self.assertGreater(final['dimension_excess'], 0)

    def test_state_count_against_explicit_six_dimensional_lattice(self):
        vectors = np.array(list(product(range(-2, 3), repeat=6)))
        squares = np.sum(vectors*vectors, axis=1)
        for d in (2, 3):
            coefficient = pi**(d/2)/gamma(d/2+1)/(2*pi)**d
            for energy in (.05, .1, .24, .26, .3, .4, .5):
                row = tp.integrated_states(d, energy)
                reference = coefficient*np.maximum(0, energy**2-squares/16)**(d/2)
                self.assertAlmostEqual(row['cumulative_per_large_volume'], float(reference.sum()),
                                       delta=2e-15)
                if energy < .25:
                    self.assertEqual(row['nonzero_kk_relative'], 0)
                    self.assertAlmostEqual(row['effective_count_dimension'], d, delta=5e-16)
                else:
                    self.assertGreater(row['nonzero_kk_relative'], 0)

    def test_retarded_two_dimensional_kernel_has_correct_fourier_transform(self):
        # r=t*sin(theta) removes the light-cone endpoint singularity.
        for time, k in ((.4, .2), (1., 2.), (3., .7), (2., 0.)):
            transform = quad(lambda angle: time*sin(angle)*j0(k*time*sin(angle)),
                             0, pi/2, epsabs=2e-13, epsrel=2e-13)[0]
            expected = sin(k*time)/k if k else time
            self.assertAlmostEqual(transform, expected, delta=4e-13)
        self.assertEqual(tp.retarded_wave_2(.5, 1), 0)
        self.assertGreater(tp.retarded_wave_2(2, 1), 0)
        self.assertAlmostEqual(tp.retarded_wave_2(2, 1), 1/(2*pi*sqrt(3)))

    def test_linear_dilaton_unitary_measure_and_scalar_mass_shift(self):
        V = .5
        canonical_norm = quad(lambda x: exp(-x*x), -12, 12)[0]
        weighted_norm = quad(lambda x: exp(-2*V*x)*exp(2*V*x-x*x), -12, 12)[0]
        self.assertAlmostEqual(canonical_norm, weighted_norm, delta=2e-14)
        # lambda=e^(V*x) chi, chi=e^(-x^2/2). The correctly conjugated
        # Dirac square has -V^2 in the weighted representation; the
        # weighted scalar Laplacian lacks it and gains +V^2 canonically.
        for x in (-3., -.2, 0., .7, 2.):
            chi = exp(-x*x/2)
            original = exp(V*x)*chi
            first = (V-x)*original
            second = ((V-x)**2-1)*original
            dirac2 = -second+2*V*first-V*V*original
            scalar = -second+2*V*first
            self.assertAlmostEqual(exp(-V*x)*dirac2, (1-x*x)*chi, delta=3e-15)
            self.assertAlmostEqual(exp(-V*x)*scalar, (1-x*x+V*V)*chi, delta=3e-15)


if __name__ == '__main__':
    unittest.main()
