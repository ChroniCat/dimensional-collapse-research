"""Whittaker, positive integrals, mode counting and rational certificates."""
from fractions import Fraction as F
from math import hypot, sqrt
import unittest

import numpy as np
from scipy.integrate import quad

from solver.quench_state_transfer import fermion_out_spinor
from solver.ramond_multiplet_gap import (fermion_circle_bound,
    fermion_mode_bound, multiplet_bound)


def exact_mixing(mass, rate, mode):
    out = fermion_out_spinor(mass, rate, mode)
    omega = hypot(mass, mode)
    cosine = sqrt((omega+mass)/(2*omega))
    sine = mode/sqrt(2*omega*(omega+mass))
    return abs(np.vdot(np.array([-sine, cosine]), out))


class RamondMultipletGap(unittest.TestCase):
    def test_analytic_mode_bounds_against_independent_whittaker(self):
        for mass, rate in ((.1, 1.), (3., 1.), (10., 1.), (20., 2.)):
            for n in (1, 3, 10, 30):
                exact = exact_mixing(mass, rate, n)
                row = fermion_mode_bound(mass, rate, n)
                self.assertLessEqual(exact, row['beta_bound']*(1+1e-10))
                if n >= rate:
                    self.assertLessEqual(exact, row['ultraviolet_bound']*(1+1e-10))
                if mass >= n/sqrt(2):
                    self.assertLessEqual(exact, row['local_bound']*(1+1e-10))
        self.assertEqual(fermion_mode_bound(10., 1., 0)['pair_excess_bound'], 0.)

    def test_phase_derivative_integrals_and_total_variation(self):
        # q=-(gamma/(2*k))*u/(1+u^2)^(3/2), ds/du=(k/gamma)*sqrt(1+u^2)/u.
        for initial in (.01, .5, 1., 3.):
            integral = quad(lambda u: u/(1+u*u)**2.5/4, initial, np.inf,
                            epsabs=1e-12, epsrel=1e-12)[0]
            self.assertAlmostEqual(integral, 1/(12*(1+initial*initial)**1.5), places=12)
        extrema = [sqrt((11-sqrt(97))/12), sqrt((11+sqrt(97))/12)]
        G = lambda u: u*(1-2*u*u)/(1+u*u)**3
        dG = lambda u: abs((1-11*u*u+6*u**4)/(1+u*u)**4)
        intervals = [0., *extrema, np.inf]
        variation = sum(quad(dG, left, right, epsabs=1e-12)[0]
                        for left, right in zip(intervals, intervals[1:]))
        self.assertAlmostEqual(variation, 2*sum(abs(G(u)) for u in extrema), places=11)

    def test_ramond_majorana_counting_and_modewise_zero_point_cancellation(self):
        # Construct CAR matrices rather than postulating a two-state vacuum
        # probability. One +/-n pair has four Fock states, with two uncoupled
        # odd states and one coupled even vacuum/pair block.
        c = np.array([[0., 1.], [0., 0.]])
        parity, identity = np.diag([1., -1.]), np.eye(2)
        first, second = np.kron(c, identity), np.kron(parity, c)
        number = first.T@first+second.T@second
        mass, k = 2.7, 1.
        omega = hypot(mass, k)
        Hf = k*(number-np.eye(4))+mass*(first.T@second.T+second@first)
        self.assertLess(np.max(np.abs(np.linalg.eigvalsh(Hf)-[-omega, 0., 0., omega])), 2e-14)
        Hb = omega*np.diag([a+b+1 for a in range(3) for b in range(3)])
        combined = np.kron(Hb, np.eye(4))+np.kron(np.eye(9), Hf)
        energies = np.linalg.eigvalsh(combined)
        self.assertAlmostEqual(energies[0], 0., places=13)
        self.assertAlmostEqual(energies[1], omega, places=13)
        # The single Ramond zero oscillator contributes -M/2; one real boson
        # contributes +M/2, and both first excitations cost M.
        zero = [mass*(b+f) for b in range(3) for f in range(2)]
        self.assertEqual(sorted(zero)[:3], [0., mass, mass])

    def test_rational_constants_and_complete_circle_excess(self):
        # Radical enclosing intervals certify the extrema bounds, no fitted UV.
        self.assertLess(F(1231, 125)**2, 97)   # 9.848^2 < 97
        self.assertGreater(F(197, 20)**2, 97) # 9.85^2 > 97
        v1lo, v1hi = (11-F(197, 20))/12, (11-F(1231, 125))/12
        v2lo, v2hi = (11+F(1231, 125))/12, (11+F(197, 20))/12
        self.assertGreater(F(31, 100)**2, v1hi)
        self.assertGreater(F(33, 25)**2, v2hi)
        self.assertLess(F(31, 100)*(1-2*v1lo)/(1+v1lo)**3, F(1, 5))
        self.assertLess(F(33, 25)*(2*v2hi-1)/(1+v2lo)**3, F(1, 6))
        self.assertLess(F(11, 120)+F(1, 4)*(F(1, 24)+F(1, 108)), F(1, 8))
        self.assertLess(F(1, 2)*F(240, 239)**2+F(1323, 3200), 1)
        for rate in (.3, 1., 2.):
            mass = max(1., 10*rate, 82*rate*rate/5)
            row = multiplet_bound(mass, rate)
            self.assertLess(row['fermion_total_D_bound'], rate*rate)
            self.assertGreater(row['multiplet_gap_bound'], mass/2)
        mass, rate = 10., 1.
        row = fermion_circle_bound(mass, rate)
        exact_finite = sum(2*hypot(mass, n)*exact_mixing(mass, rate, n)**2
                           for n in range(1, row['fermion_cutoff']+1))
        self.assertLess(exact_finite, row['fermion_finite_D_bound'])
        extended = sum(fermion_mode_bound(mass, rate, n)['pair_excess_bound']
                       for n in range(row['fermion_cutoff']+1, 10001))
        self.assertLess(extended, row['fermion_tail_D_bound'])


if __name__ == '__main__':
    unittest.main()
