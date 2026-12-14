"""Independent mode, geometry, subtraction, Ward and exterior controls."""
from math import cos, cosh, exp, log, pi, sin, sqrt, tanh
import unittest

import numpy as np
from scipy.integrate import quad, solve_ivp

from solver.axis_radial import (asymptotic, coefficients, conservation,
                                radial_mode, sphere_weights, stress)
from solver.axis_minimal import stress as original_axis
from solver.axis_quantum import stress as conformal


def geometric_coefficients(rho, z):
    """Independent contraction of the six warped-product sectional curvatures."""
    h, r = 1/cosh(rho)**2, tanh(rho)
    sectional = np.array([[0., 2*h-1, -1., -h], [2*h-1, 0., -1., -h],
                          [-1., -1., 0., 2*h], [-h, -h, 2*h, 0.]])
    ric = sectional.sum(axis=1)
    R, ric2, riem2 = ric.sum(), ric@ric, 2*np.sum(sectional**2)
    Rp, Rpp = -8*r*h, 16*h-24*h*h
    lapR = Rpp+(2*r+h/r)*Rp
    a1 = R/6-z*R
    a2 = ((5-60*z+180*z*z)*R*R-2*ric2+2*riem2+(12-60*z)*lapR)/360
    hp, hpp = -2*r*h, 4*h-6*h*h
    scalar_lap_h = hpp+(2*r+h/r)*hp
    lapric = [scalar_lap_h+2*r*r*(ric[2]-ric[0]),
              2*scalar_lap_h+4*r*r*(ric[0]-ric[2])+2*(h/r)**2*(ric[3]-ric[2]),
              2*(h/r)**2*(ric[2]-ric[3])]
    mixed = []
    for i, HessR, LapRic in zip((0, 2, 3), (r*Rp, Rpp, h/r*Rp), lapric):
        mixed.append((z-1/6)*R*ric[i]/6+(1/30-z/6)*HessR-LapRic/60
                     +ric[i]**2/45-2*np.sum(sectional[i]**2)/90
                     -(sectional[i]@ric)/90)
    return a1, a2, np.array(mixed)


def exterior_integral(b=1., terms=6):
    """Proper-time integral of image kernels, not the Bessel formula."""
    Fs, As = [], []
    for n in range(1, terms+1):
        a = pi*pi*n*n
        def kernel(t):
            return exp(-b*t-a/t)/(8*pi*pi*t*t)
        Fs.append(quad(kernel, 0., np.inf, epsabs=2e-17, epsrel=1e-11)[0])
        As.append(quad(lambda t: kernel(t)*(1/(2*t)+b/3),
                       0., np.inf, epsabs=2e-17, epsrel=1e-11)[0])
    return sum(Fs), sum(As)


class AxisRadial(unittest.TestCase):
    def test_modes_normalization_and_differential_equation(self):
        for j, n, z in ((0, 0, 0.), (1, 3, 0.), (2, 1, .07), (0, 4, 1/6)):
            norm = quad(lambda r: r*radial_mode(r, n, j, z)['value']**2,
                        0., 1., epsabs=2e-11, epsrel=2e-11)[0]
            self.assertAlmostEqual(norm, 1., delta=3e-11)
            overlap = quad(lambda r: r*radial_mode(r, n, j, z)['value']*
                           radial_mode(r, n+1, j, z)['value'],
                           0., 1., epsabs=2e-11, epsrel=2e-11)[0]
            self.assertAlmostEqual(overlap, 0., delta=3e-11)
            a, ep = abs(j), 1e-5
            E = radial_mode(.3, n, j, z)['eigenvalue']
            c = (4*a*(a+1)/3-E+2-2*z)/(4*(a+1))
            initial = [ep**a*(1+c*ep*ep), a*ep**(a-1)+c*(a+2)*ep**(a+1)]
            def rhs(beta, y):
                s, q = sin(beta), cos(beta)
                Q = 1+4*z+(1-6*z)/(q*q)
                return [y[1], -(q/s-s/q)*y[1]+(Q+j*j/(s*s*q*q)-E)*y[0]]
            sol = solve_ivp(rhs, (ep, 1.), initial, method='DOP853',
                            rtol=2e-12, atol=2e-13, dense_output=True)
            leading = radial_mode(sin(ep), n, j, z)['value']/initial[0]
            for beta in (.2, .5, 1.):
                expected = radial_mode(sin(beta), n, j, z)['value']/leading
                self.assertAlmostEqual(sol.sol(beta)[0], expected, delta=3e-10)

    def test_heat_counterterms_from_warped_geometry(self):
        for rho in (.3, 1., 2.5):
            for z in (0., .07, 1/6):
                a1, a2, M = geometric_coefficients(rho, z)
                got = coefficients(rho, z)
                self.assertAlmostEqual(got['a1'], a1, delta=4e-15)
                self.assertAlmostEqual(got['a2'], a2, delta=4e-15)
                np.testing.assert_allclose(got['M'], M, atol=3e-15, rtol=0)
                self.assertAlmostEqual(got['c2'][0], got['h']**2*got['c2bar'][0], delta=3e-14)

    def test_singular_parametrix_geometry_by_exact_geodesics(self):
        # Derive the first two coefficients directly from geodesic lengths and
        # Jacobi determinants, without using the local conversion polynomials.
        for rho in (.3, 1., 2.):
            p = np.longdouble(rho)
            h = 1/np.cosh(p)**2
            x = 1-h
            ds = np.linspace(.02, .06, 17, dtype=np.longdouble)
            radial, sphere = [], []
            for d in ds:
                minus, plus = p-d/2, p+d/2
                rm, rp = np.tanh(minus), np.tanh(plus)
                sb = np.arctan(np.sinh(plus))-np.arctan(np.sinh(minus))
                ug = d/np.sinh(d)*np.sqrt(d/(rm*rp*d+rp-rm))
                ub = np.sqrt(2*sb/np.sin(2*sb))
                f = 1/(np.cosh(minus)*np.cosh(plus))
                radial.append(f*ub/(sb*sb/2)-ug/(d*d/2))
                s = 2*np.arcsinh(np.sinh(d/2)/np.sqrt(h))
                ug = (s/np.sinh(s)*np.sqrt(np.sinh(d)/np.sin(d))
                      *np.sqrt(s/(x*s+h*np.sinh(s))))
                ub = np.sqrt(d/np.sin(d))
                sphere.append(h*ub/(d*d/2)-ug/(s*s/2))
            for values, expected in ((radial, (24*h*h+8*h-11)/360),
                                     (sphere, (4*h*h+3*h-11)/(360*h))):
                poly = np.polynomial.polynomial.polyfit(np.array(ds*ds/.0036, float),
                                                        np.array(values, float), 5)
                self.assertAlmostEqual(poly[0], float((1+h)/6), delta=2e-11)
                self.assertAlmostEqual(poly[1]/.0036, float(expected), delta=3e-8)

    def test_angular_acceleration_against_direct_spectrum(self):
        for t in (2e-5, .002, .014):
            masses = np.array([90., 124., 500., 10000.])
            accelerated = sphere_weights(t, masses)
            direct = sphere_weights(t, masses, 'exact')
            self.assertLess(float(np.max(abs((accelerated-direct)/(1+abs(direct))))), 5e-14)

    def test_original_axis_and_all_radial_conformal_control(self):
        for z in (0., .07):
            ref, got = original_axis(z), stress(0., z)
            for key in ('wick', 'DA', 'DB', 'energy', 'azimuthal', 'radial', 'circle'):
                self.assertAlmostEqual(got[key], ref[key], delta=3e-9)
        for rho in (.3, 1.5, 3.):
            for mu in (.5, 1., 2.):
                got, ref = stress(tanh(rho), 1/6, mu), conformal(tanh(rho), mu)
                for key in ('energy', 'azimuthal', 'radial', 'circle', 'trace'):
                    self.assertAlmostEqual(got[key], ref[key], delta=2e-9)

    def test_independent_radial_conservation_and_trace(self):
        for rho in (.3, 1.2, 1.8):
            ward = conservation(rho, step=.01)
            self.assertLess(abs(ward['residual']), 5e-9)
            q = stress(tanh(rho))
            self.assertAlmostEqual(q['trace'], -.5*q['lap_wick']+q['local_zeta0'], delta=3e-16)
        # The trace is algebraic here because DC uses the spectral field
        # equation. The differentiated Ward test above is the independent one.

    def test_exterior_proper_time_and_conformal_limit(self):
        F, A = exterior_integral()
        result = asymptotic()
        self.assertAlmostEqual(result['wick'], -1/(16*pi*pi)+F, delta=3e-15)
        self.assertAlmostEqual(result['azimuthal'], 1/(384*pi*pi)+A, delta=3e-15)
        self.assertAlmostEqual(result['circle'], 3/(128*pi*pi)-3*A, delta=3e-15)
        for mu in (.5, 1., 2.):
            ref, got = conformal(1., mu), asymptotic(1/6, mu)
            for key in ('energy', 'azimuthal', 'radial', 'circle', 'trace'):
                self.assertAlmostEqual(got[key], ref[key], delta=1e-16)
        near = stress(tanh(3.))
        self.assertLess(abs(near['azimuthal']-result['azimuthal']), 1.1e-5)
        self.assertLess(abs(near['circle']-result['circle']), 2.3e-5)


if __name__ == '__main__':
    unittest.main()
