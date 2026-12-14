"""Original metric, geodesic, spectral, and finite-collapse controls."""
from fractions import Fraction as F
from math import cosh, exp, factorial, log, pi, sqrt
import unittest

import numpy as np
from scipy.integrate import quad, solve_ivp

from solver import compact_kasner as ck


def metric_curvature(time, p, q, a0=1., b0=1.):
    """Direct coordinate Christoffel/Riemann construction, no reduced formulas."""
    a, b = a0*time**float(p), b0*time**(-float(q))
    powers = np.array([0., float(p), float(p), -float(q)])
    diagonal = np.array([-1., a*a, a*a, b*b])
    g = np.diag(diagonal)
    inverse = np.linalg.inv(g)
    dg = np.zeros((4, 4, 4))
    ddg = np.zeros((4, 4, 4, 4))
    dg[0] = np.diag(2*powers*diagonal/time)
    ddg[0, 0] = np.diag(2*powers*(2*powers-1)*diagonal/time**2)
    dinverse = np.array([-inverse@dg[k]@inverse for k in range(4)])
    connection = np.zeros((4, 4, 4))
    derivative = np.zeros((4, 4, 4, 4))
    for A in range(4):
        for B in range(4):
            for C in range(4):
                connection[A, B, C] = sum(inverse[A, D]*(dg[B, D, C]+dg[C, D, B]-dg[D, B, C])
                                          for D in range(4))/2
                for E in range(4):
                    derivative[E, A, B, C] = sum(
                        dinverse[E, A, D]*(dg[B, D, C]+dg[C, D, B]-dg[D, B, C])
                        +inverse[A, D]*(ddg[E, B, D, C]+ddg[E, C, D, B]-ddg[E, D, B, C])
                        for D in range(4))/2
    riemann = np.zeros((4, 4, 4, 4))
    for A in range(4):
        for B in range(4):
            for C in range(4):
                for D in range(4):
                    riemann[A, B, C, D] = (derivative[C, A, D, B]-derivative[D, A, C, B]
                        +sum(connection[A, C, E]*connection[E, D, B]
                             -connection[A, D, E]*connection[E, C, B] for E in range(4)))
    ricci = np.einsum('abad->bd', riemann)
    lower = np.einsum('ai,ibcd->abcd', g, riemann)
    kretschmann = np.einsum('abcd,abcd,a,b,c,d->', lower, lower,
                            np.diag(inverse), np.diag(inverse), np.diag(inverse), np.diag(inverse))
    orthonormal = np.diag(ricci)/np.abs(diagonal)
    return orthonormal, float(kretschmann), connection


class CompactKasner(unittest.TestCase):
    def test_curvature_from_original_metric(self):
        for p, q in ((F(2, 3), F(1, 3)), (F(3, 5), F(1, 5)),
                     (F(2, 5), F(1, 10)), (0, -1), (F(4, 5), F(2, 5))):
            for t in (.25, 1., 7.):
                direct, K, _ = metric_curvature(t, p, q, a0=1.2, b0=.7)
                row = ck.power_law_geometry(t, p, q, a0=1.2, b0=.7)
                np.testing.assert_allclose(direct, [row['ricci00'], row['ricci_plane'],
                                           row['ricci_plane'], row['ricci_circle']],
                                           atol=2e-12, rtol=2e-12)
                self.assertAlmostEqual(K, row['kretschmann'], delta=2e-11*(1+abs(K)))
        self.assertEqual(ck.power_law_geometry(1)['kretschmann'], float(F(64, 27)))
        self.assertEqual(ck.power_law_geometry(1)['source_density'], 0.)

    def test_nec_region_and_canonical_scalar_source(self):
        # Exact rational boundary comparison, independently from the interval helper.
        for k in range(1, 25):
            q = F(k, 60)
            region = ck.nec_region(q)
            self.assertEqual(region['feasible'], int(3*q <= 1))
            for p in (q*(q+1)/(1-q), 1-q, (q*(q+1)/(1-q)+1-q)/2):
                ricci, _, _ = metric_curvature(1., p, q)
                expected = (p*(1-q)-q*(1+q), 2*p*(1-p-q))
                np.testing.assert_allclose([ricci[0]+ricci[1], ricci[0]+ricci[3]],
                                           list(map(float, expected)), atol=2e-15, rtol=0)
        for q in (F(0), F(1, 10), F(1, 5), F(1, 3)):
            p, amplitude = ck.scalar_power(q)
            for t in (.4, 3.):
                direct, _, _ = metric_curvature(t, p, q)
                # For a homogeneous minimally coupled scalar, R_ab=phi_a phi_b
                # in the normalization 8*pi*G=1, including the spatial equations.
                np.testing.assert_allclose(direct, [amplitude**2/t**2, 0, 0, 0], atol=4e-15)
                kg = -amplitude/t**2+float(2*p-q)*amplitude/t**2
                self.assertLess(abs(kg), 2e-15)

    def test_geodesics_against_killing_quadrature(self):
        for timelike, momenta in ((True, (0., 0., 0.)), (True, (.3, .4, 1.)),
                                  (False, (0., 0., 1.)), (False, (.6, .8, 0.)),
                                  (False, (.3, .4, .7))):
            Px, Py, J = momenta
            energy = sqrt(int(timelike)+Px*Px+Py*Py+J*J)
            length = ck.affine_parameter(15., plane_momentum=np.hypot(Px, Py),
                                         circle_momentum=J, timelike=timelike)
            start = np.array([1., 0., 0., 0., energy, Px, Py, J])
            sol = solve_ivp(ck.geodesic_rhs, (0., length), start,
                            method='DOP853', rtol=2e-12, atol=2e-13)
            self.assertTrue(sol.success)
            t, _, _, _, ut, ux, uy, uz = sol.y[:, -1]
            a, b = t**(2/3), t**(-1/3)
            self.assertLess(abs(t-15.), 2e-9)
            np.testing.assert_allclose([a*a*ux, a*a*uy, b*b*uz], momenta, atol=2e-10)
            self.assertLess(abs(-ut*ut+a*a*(ux*ux+uy*uy)+b*b*uz*uz+int(timelike)), 3e-10)
        for q, expected in ((F(1, 3), 1.5*(100**(2/3)-1)), (1, log(100)), (2, .99)):
            direct = ck.affine_parameter(100., p=0, q=q, plane_momentum=0,
                                         circle_momentum=1, timelike=False)
            self.assertAlmostEqual(direct, expected, delta=2e-11)

    def test_heat_against_direct_spectral_sum_and_log_derivative(self):
        ns = np.arange(-5000, 5001)
        b = 1.3
        def direct_density(sigma):
            return np.exp(-sigma/b**2*ns*ns).sum()/(8*pi*pi*b*sigma)
        for u in np.r_[np.logspace(-4, 2, 21), pi*(1-1e-8), pi*(1+1e-8)]:
            sigma = b*b*u
            row = ck.frozen_heat(b, sigma)
            reference = direct_density(sigma)
            self.assertLess(abs(row['heat_density']/reference-1), 4e-15)
            step = .0003
            logs = [log(direct_density(sigma*exp(k*step))) for k in (-2, -1, 1, 2)]
            ds = -2*(logs[0]-8*logs[1]+8*logs[2]-logs[3])/(12*step)
            self.assertLess(abs(row['spectral_dimension']-ds), 2e-10)
            self.assertLessEqual(row['relative_series_tail'], 1e-15)
            self.assertLessEqual(row['dimension_series_tail'], 1e-15)
            if u >= 1:
                self.assertLessEqual(row['spectral_dimension']-2, ck.dimension_excess_bound(u)+1e-14)
        self.assertEqual(ck.frozen_heat(1, 1e-4)['spectral_dimension'], 3.)
        self.assertLess(ck.frozen_heat(1, 9)['spectral_dimension'], 2.01)

    def test_ball_volume_and_persistent_thresholds(self):
        for b in (.07, .3, 2.):
            for r in (.01, .2, 1., 4., 20.):
                reference = quad(lambda y: pi*(r*r-y*y), -min(r, pi*b), min(r, pi*b),
                                 epsabs=1e-12, epsrel=1e-12)[0]
                self.assertAlmostEqual(ck.ball_volume(b, r), reference, delta=3e-13*(1+reference))
                h = 1e-5
                numeric = (log(ck.ball_volume(b, r*exp(h)))-log(ck.ball_volume(b, r*exp(-h))))/(2*h)
                self.assertLess(abs(ck.volume_dimension(b, r)-numeric), 2e-8)
        for q in (F(1, 3), F(1, 5), F(1, 10)):
            t = ck.heat_threshold_time(q, 1, .01, 1e-6)
            tv = ck.volume_threshold_time(q, 1, .1, .01)
            for ratio in (1., 2., 100.):
                b = (ratio*t)**(-float(q))
                self.assertLessEqual(ck.frozen_heat(b, .01)['nonzero_heat_norm'], 1e-6*(1+2e-14))
                bv = (ratio*tv)**(-float(q))
                self.assertLessEqual(ck.volume_dimension(bv, .1), 2.01+1e-14)

    def test_exact_coarse_spectral_certificate(self):
        result = ck.coarse_spectral_certificate()
        # Independent Horner construction for the finite exponential lower bound.
        polynomial = F(1)
        for k in range(32, 0, -1):
            polynomial = 1+F(9, k)*polynomial
        self.assertEqual(polynomial, result['exponential_partial_sum'])
        self.assertGreater(polynomial, 8000)
        self.assertLess(result['dimension_excess_upper'], F(1, 100))
        self.assertEqual(result['dimension_excess_upper'], F(2304288000, 511808023999))

    def test_compact_milne_flatness_does_not_remove_holonomy(self):
        c = .17
        for u in (.01, .4, 10.):
            ricci, K, connection = metric_curvature(u, 0, -1, b0=c)
            np.testing.assert_allclose(ricci, 0, atol=2e-12)
            self.assertLess(abs(K), 1e-20)
            # Coordinate parallel transport along theta; transform into an
            # orthonormal frame independently at the start/end of the loop.
            basis = np.diag([1., 1/(c*u)])
            omega = connection[np.ix_([0, 3], [3], [0, 3])][:, 0, :]
            sol = solve_ivp(lambda theta, v: (-omega@v.reshape(2, 2)).ravel(),
                            (0., 2*pi), basis.ravel(), rtol=2e-12, atol=2e-13,
                            method='DOP853')
            actual = np.diag([1., c*u])@sol.y[:, -1].reshape(2, 2)
            np.testing.assert_allclose(actual, ck.milne_holonomy(c), atol=3e-12)
            self.assertAlmostEqual(np.trace(actual), 2*cosh(2*pi*c), delta=5e-12)


if __name__ == '__main__':
    unittest.main()
