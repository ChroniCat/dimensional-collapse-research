"""Independent checks of the four-dimensional scattering and local subtraction."""
from math import log, pi, sqrt
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from solver.axis_minimal import (CONFIGURATIONS, coefficients, densities,
                                 finite_parts, heat, jost_norm, stress)
from solver.axis_quantum import stress as conformal_stress


def geometric_coefficients(x):
    """Calculate from curvature contractions, not from fitted heat kernels.

    Sectional curvatures (12,13,14,23,24,34) at the axis are
    (1,-1,-1,-1,-1,2), with 1,2 sphere and 3,4 transverse directions.
    Ric_A=-1-rho²+O(rho^4), Ric_rho=-2rho²+O(rho^4), Ric_circle=0.
    Cartesian expansion gives Lap Ric_A=Lap Ric_B=-4.
    """
    sectional = np.array([[0., 1., -1., -1.], [1., 0., -1., -1.],
                          [-1., -1., 0., 2.], [-1., -1., 2., 0.]])
    ric = sectional.sum(axis=1)
    R, Ric2, Riem2, lapR = ric.sum(), ric@ric, 2*np.sum(sectional**2), -16.
    Q, lapQ = x*R, x*lapR
    a1 = R/6-Q
    a2 = (5*R*R-2*Ric2+2*Riem2+12*lapR-60*R*Q+180*Q*Q-60*lapQ)/360
    result = dict(a0=1., a1=a1, a2=a2, c0=.5)
    for label, i, hessR in [('A', 0, 0.), ('B', 2, -8.)]:
        ricci, lapRic = ric[i], -4.
        riem_contraction = 2*np.sum(sectional[i]**2)
        ric_riem = sectional[i]@ric
        # Mixed derivative of the first full off-diagonal heat coefficient,
        # with Van Vleck determinant included; Synge's identity fixes the sign.
        mixed = (Q*ricci/6-R*ricci/36-x*hessR/6+hessR/30-lapRic/60+
                 ricci**2/45-riem_contraction/90-ric_riem/90)
        result['c1'+label] = a1/2-ricci/6
        result['c2'+label] = a2/2+mixed
    return result


class AxisMinimal(unittest.TestCase):
    def test_geometric_counterterms(self):
        for x in (0., 1/12, 1/6):
            found = coefficients(x)
            for key, expected in geometric_coefficients(x).items():
                self.assertAlmostEqual(found[key], expected, delta=3e-16)

    def test_jost_elementary_and_removable_pole(self):
        for x in (0., 1/6):
            for l in (0, 1, 3):
                for k in (.2, .7, 2.3, 5.):
                    a, b = densities(k, l, x)
                    self.assertAlmostEqual(float(a/jost_norm(k, l, 0, x)), 1., delta=3e-14)
                    self.assertAlmostEqual(float(b/(4*jost_norm(k, l, 1, x))), 1., delta=3e-14)
                v = sqrt(l*(l+1)+4*x)
                if v:
                    self.assertAlmostEqual(float(densities(v, l, x)[1]), 2*v*v/pi, delta=2e-14)
        self.assertEqual(densities(0., 0)[1], 0.)

    def test_original_radial_scattering_normalization(self):
        # Integrate the actual 4D Schrodinger equation. Its wave amplitude at
        # large rho independently fixes delta(k-k') normalization.
        cases = [(0, 0, .7, 0.), (2, 0, 2.3, 0.), (1, 1, 1.8, 0.),
                 (3, 1, 3.7, 1/6), (0, 0, .8, 1/6)]
        for l, j, k, x in cases:
            a, v2, ep = abs(j), l*(l+1)+4*x, 2e-5
            first = -(k*k-v2-1/3+a*a/3)/(4*(a+1))
            initial = [ep**(a+.5)*(1+first*ep**2),
                       (a+.5)*ep**(a-.5)+first*(a+2.5)*ep**(a+1.5)]
            def equation(rho, y):
                potential = (a*a-.25)/np.sinh(rho)**2+(v2+.25)/np.cosh(rho)**2
                return y[1], (potential-k*k)*y[0]
            sol = solve_ivp(equation, [ep, 20.], initial, method='DOP853',
                            rtol=3e-12, atol=1e-13)
            self.assertTrue(sol.success)
            p, dp = sol.y[:, -1]
            observed = sqrt(p*p+(dp/k)**2)
            expected = sqrt(2/(pi*jost_norm(k, l, j, x)))
            self.assertAlmostEqual(observed/expected, 1., delta=3e-10)

    def test_short_time_geometry(self):
        for x in (0., 1/6):
            c = geometric_coefficients(x)
            previous = None
            for t in (.01, .005, .002):
                kernels = heat(t, x)*16*pi*pi*np.array([t*t, t**3, t**3])
                expansion = np.array([1+c['a1']*t+c['a2']*t*t,
                                      .5+c['c1A']*t+c['c2A']*t*t,
                                      .5+c['c1B']*t+c['c2B']*t*t])
                error = np.max(abs(kernels-expansion))
                self.assertLess(error/t**3, 1.)
                if previous is not None:
                    self.assertLess(error, previous/5)
                previous = error

    def test_conformal_control_in_original_metric(self):
        # Independent round-six method: compact product determinant + Weyl
        # anomaly. This tests absolute finite parts, not only residues/trace.
        for mu in (.5, 1., 2.):
            observed, expected = stress(1/6, mu), conformal_stress(0., mu)
            for key in ('energy', 'azimuthal', 'radial', 'circle', 'trace'):
                self.assertAlmostEqual(observed[key], expected[key], delta=2e-10)

    def test_cutoff_quadrature_and_spectral_tail_controls(self):
        for x in (0., 1/6):
            base = stress(x)
            for i in range(len(CONFIGURATIONS)):
                observed = stress(x, configuration=i)
                for key in ('wick', 'azimuthal', 'radial'):
                    self.assertAlmostEqual(observed[key], base[key], delta=2e-9)
                self.assertLess(finite_parts(x, i)['fit_residual'], 1e-10)

    def test_scale_trace_and_common_fall(self):
        for x in (0., 1/6):
            c = geometric_coefficients(x)
            base = stress(x)
            for mu in (.5, 1., 2.):
                row = stress(x, mu)
                self.assertAlmostEqual(row['trace'], (6*x-1)*row['lap_wick']/2+row['local_zeta0'], delta=2e-17)
                self.assertAlmostEqual(row['wick']-base['wick'], log(mu)*c['a1']/(8*pi*pi), delta=2e-17)
                self.assertAlmostEqual(row['radial'], row['circle'], delta=2e-17)
                self.assertAlmostEqual(row['energy']+row['azimuthal'], 0., delta=2e-17)
                self.assertAlmostEqual(-row['fall_energy']+row['fall_radial']+row['azimuthal']+row['circle'], row['trace'], delta=2e-17)
                self.assertAlmostEqual(row['fall_energy']*row['fall_radial']-row['flux_magnitude']**2,
                                       row['energy']*row['radial'], delta=2e-17)
            self.assertAlmostEqual(stress(x, 2.)['azimuthal']-base['azimuthal'],
                                   log(2)/(16*pi*pi) if x==0 else log(2)/(96*pi*pi), delta=2e-17)
            self.assertAlmostEqual(stress(x, 2.)['radial']-base['radial'],
                                   log(2)/(48*pi*pi) if x==0 else -log(2)/(96*pi*pi), delta=2e-17)

    def test_parameter_boundaries(self):
        for x in (-.01, .2, float('nan')):
            with self.assertRaises(ValueError):
                stress(x)
        for t in (0., .0001):
            with self.assertRaises(ValueError):
                heat(t)
        with self.assertRaises(ValueError):
            finite_parts(configuration=-1)


if __name__ == '__main__':
    unittest.main()
