"""Independent constraint evolution, oscillator spectrum and UV checks."""
from math import exp, hypot, sqrt
from fractions import Fraction
import unittest

import mpmath as mp
import numpy as np
from scipy.integrate import quad

from experiments.lightcone_constraints import trajectory
from solver import lightcone_constraints as lc
from solver.worldsheet_quench_bounds import exact_zero_mode


def independent_out_mode(mass, rate, mode):
    # Stable imaginary-order Hankel identity, evaluated independently with
    # arbitrary-precision Bessel J (the production bounds use no exact modes).
    with mp.workdps(60):
        x, k = mp.mpf(mass)/rate, mp.mpf(mode)/rate
        if not mode:
            hankel = lambda z: mp.hankel2(0, z)
        else:
            hankel = lambda z: (mp.besselj(-1j*k, z)-mp.exp(-mp.pi*k)*
                                mp.besselj(1j*k, z))/mp.sinh(mp.pi*k)
        factor = mp.sqrt(mp.pi)/(2*mp.sqrt(rate))*mp.exp(mp.pi*k/2-1j*mp.pi/4)
        value, derivative = factor*hankel(x), factor*rate*x*mp.diff(hankel, x)
        omega = mp.sqrt(mode*mode+mass*mass)
        # Compute small Bogoliubov mixing before conversion to binary float.
        mixing = mp.sqrt(omega/2)*value-1j*derivative/mp.sqrt(2*omega)
        return float(abs(mixing)), float(omega*abs(mixing)**2)


class ImprovedLightconeConstraints(unittest.TestCase):
    def test_direct_sourced_evolution_preserves_all_constraints(self):
        rows = trajectory(.7, 1.3, .8)
        for row in rows:
            for key in ('virasoro_residual', 'mean_energy_residual',
                        'longitudinal_shape_error', 'longitudinal_velocity_error'):
                self.assertLess(row[key], 2e-9)
        self.assertGreater(rows[-1]['longitudinal_spatial_spread'], .001)

    def test_single_transverse_mode_forces_longitudinal_double_mode(self):
        a, beta, mass, amplitude, n = 1.3, .7, 2., .4, 1
        sigma = 2*np.pi*np.arange(65)/65
        y, dy = amplitude*np.cos(n*sigma), np.zeros_like(sigma)
        h, j = lc.densities(y, dy, mass)
        u, du = lc.reconstruct_longitudinal(h, j, a, beta)
        expected = beta*amplitude**2*(mass**2-n*n)/(4*((a*beta)**2+4*n*n))
        self.assertLess(np.max(np.abs(u-expected*np.cos(2*n*sigma))), 3e-15)
        self.assertGreater(abs(expected), .01)
        # A travelling wave has nonzero level matching and cannot receive a
        # periodic longitudinal completion without additional compensating modes.
        with self.assertRaises(ValueError):
            lc.reconstruct_longitudinal(*lc.densities(y, np.sin(n*sigma), mass), a, beta)

    def test_vacuum_subtraction_negative_spectrum_and_orthogonal_bound(self):
        for mass in (.1, 1., 10.):
            value, derivative = exact_zero_mode(mass, 1.)
            row = lc.oscillator_coefficients(value, derivative, mass)
            A, B, size = row['A'], row['B'], 120
            number = np.arange(size)
            H = np.diag(A*number.astype(complex))
            pair = B*np.sqrt(number[2:]*(number[2:]-1))/2
            H += np.diag(pair, 2)+np.diag(pair.conjugate(), -2)
            spectrum = np.linalg.eigvalsh(H)
            self.assertLess(spectrum[0], 0)
            self.assertAlmostEqual(spectrum[0], row['all_spectrum_bottom'], places=10)
            self.assertGreaterEqual(np.linalg.eigvalsh(H[1:, 1:])[0]+1e-10,
                                    row['orthogonal_gap_bound'])

    def test_phase_cancellation_bound_against_imaginary_order_hankel(self):
        for mass, rate in ((.3, 1.), (3., 1.), (10., 1.), (6., 2.)):
            for n in (0, 1, 3, 10, 30):
                exact, energy = independent_out_mode(mass, rate, n)
                bound = lc.mode_mixing_bound(mass, rate, n)
                self.assertLessEqual(exact, bound['beta_bound']*(1+2e-12))
                self.assertLessEqual(energy, bound['vacuum_excess_bound']*(1+3e-12))
        # Independently integrate |F'| to check the total variation constant.
        def absolute_derivative(u):
            return abs(u*(-u**4+10*u*u-4)/(2*(1+u*u)**4))
        roots = [0., *lc.F_EXTREMA]
        variation = sum(quad(absolute_derivative, left, right,
                            epsabs=1e-12)[0]
                        for left, right in zip(roots, roots[1:]))
        variation += quad(absolute_derivative, roots[-1], np.inf, epsabs=1e-12)[0]
        self.assertAlmostEqual(variation, 2*lc.F_VARIATION_HALF, places=11)

    def test_full_circle_bound_has_summable_tail_and_positive_excited_gap(self):
        mass, rate, cutoff = 10., 1., 10
        certified = lc.circle_vacuum_bound(mass, rate, cutoff)
        # Independent exact finite sum must lie below the finite analytic bound.
        exact_finite = independent_out_mode(mass, rate, 0)[1]+2*sum(
            independent_out_mode(mass, rate, n)[1] for n in range(1, cutoff+1))
        self.assertLess(exact_finite, certified['finite_D_bound'])
        # Sum a much longer sequence of rigorous mode bounds and check the
        # separate analytic tail dominates it. Missing terms are not discarded.
        partial_tail = 2*sum(lc.mode_mixing_bound(mass, rate, n)['vacuum_excess_bound']
                             for n in range(cutoff+1, 5001))
        self.assertLess(partial_tail, certified['tail_D_bound'])
        self.assertGreater(certified['orthogonal_gap_bound'], 9.)
        for later in (10., 30., 100.):
            self.assertGreater(lc.circle_vacuum_bound(later, rate)['orthogonal_gap_bound'],
                               .9*later)

    def test_all_future_rational_constant_certificate(self):
        # Squaring positive quantities certifies K=7*sqrt(21)/225 < 1/7.
        self.assertLess(49*49*21, 225*225)
        self.assertLess(Fraction(1, 14)+Fraction(5, 174), Fraction(11, 100))
        self.assertLess(Fraction(15, 58), Fraction(3, 10))
        coarse = Fraction(4500, 1521)+Fraction(363, 1000000)+Fraction(27, 200)
        self.assertLess(coarse, Fraction(31, 10))
        for rate in (.1, .3, 1., 2., 5.):
            threshold = lc.uniform_half_gap_threshold(rate)
            for mass in (threshold, 2*threshold):
                self.assertGreater(lc.circle_vacuum_bound(mass, rate)['orthogonal_gap_bound'],
                                   mass/2)


if __name__ == '__main__':
    unittest.main()
