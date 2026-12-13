import unittest
from math import exp, log, sqrt

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import j0

from experiments.pulse import checks, extremum, extrema, fields, last_time, trace
from experiments.pulse_cloud import cloud, distance, launch, summary


class Pulse(unittest.TestCase):
    def test_field_equations(self):
        for row in checks():
            for name in ("wave_residual", "gamma_integral_error",
                         "gamma_t_error", "gamma_x_error"):
                self.assertLess(row[name], 1.e-9)

    def test_bessel_integral(self):
        for t, x in [(0., 0.), (.6, 1.1), (-2., .5), (4., 4.)]:
            val = quad(lambda k: np.exp(-k)*np.cos(k*t)*j0(k*x), 0., 48.,
                       epsabs=1e-12, epsrel=1e-12)[0]
            self.assertAlmostEqual(-4*val, fields(t, x, 4.)[0], places=10)

    def test_axis_and_reflection_symmetry(self):
        for t in np.linspace(-3., 3., 31):
            psi, g, _, dx, gt, gx = fields(t, 0., 4.)
            self.assertAlmostEqual(psi, -4/(1+t*t))
            np.testing.assert_allclose([g, dx, gt, gx], 0., atol=1e-14)
            a, b = fields(t, 1., 4.), fields(-t, -1., 4.)
            np.testing.assert_allclose(a[:2], b[:2], atol=1e-13)
            np.testing.assert_allclose(a[2:], -np.array(b[2:]), atol=1e-13)

    def test_envelope_and_duration(self):
        for row in extrema():
            self.assertLess(row["abs_error"], 1.e-11)
        for target in (exp(-4), .02, .05, .2, .5, .95):
            t = last_time(target, 4.)
            self.assertAlmostEqual(extremum(t, 4.)[1], target, places=12)
            self.assertGreater(extremum(t+.01, 4.)[1], target)
        self.assertIsNone(last_time(.01, 4.))
        self.assertEqual(last_time(.05, log(20)), 0.)

    def test_local_energy(self):
        d = trace(4., .1, 0.)
        np.testing.assert_allclose(d["x"], 0., atol=1e-12)
        self.assertAlmostEqual(max(d["E_local"]), sqrt(1+.01*exp(8)))
        np.testing.assert_allclose(d["H"]-d["H"][0], d["work"], atol=1e-9)
        for j in (0., .1):
            a, b = trace(4., j, 2.), trace(4., j, 2., step=.0125)
            np.testing.assert_allclose(a["x"], b["x"], rtol=0., atol=1e-9)


class Cloud(unittest.TestCase):
    def test_zero_amplitude(self):
        d = cloud(16, 0.)
        np.testing.assert_allclose(d["D"], d["x"], atol=1e-13)
        np.testing.assert_allclose(d["R"], 1.)
        np.testing.assert_allclose(d["p"], 0.)
        np.testing.assert_allclose(np.ptp(d["arc"], axis=0), 0.)

    def test_signed_meridian_against_rapidity(self):
        # Independent variables x,eta. With no angular momenta the geodesic
        # equation for rapidity only needs b=gamma-psi and its derivatives.
        d = cloud(32)
        x0 = launch(32, 4.)[0]
        def rhs(t, state):
            x, eta = np.split(state, 2)
            v = np.tanh(eta)
            h = 1.e-5
            def b(t, x):
                value = fields(t, x, 4.)
                return value[1]-value[0]
            bx = (b(t, x+h)-b(t, x-h))/(2*h)
            bt = (b(t+h, x)-b(t-h, x))/(2*h)
            return np.r_[v, -bx-v*bt]
        sol = solve_ivp(rhs, (-5., 5.), np.r_[x0, np.zeros_like(x0)],
                        t_eval=d["t"], method="RK45", rtol=1e-10, atol=1e-12)
        self.assertTrue(sol.success)
        np.testing.assert_allclose(sol.y[:32].T, d["x"], atol=5e-8, rtol=0.)
        self.assertTrue(np.all(d["x"][100] < 0))
        self.assertTrue(np.all(d["x"][-1] > 0))

    def test_shape_and_quadrature(self):
        d = cloud(128)
        rows = list(summary(d))
        self.assertGreater(rows[0]["ratio"], .98)
        self.assertLess(rows[100]["ratio"], .005)
        self.assertGreater(rows[200]["rms_arc"], .3)
        for i in (0, 88, 100, 130, 200):
            D64 = distance(d["t"][i], d["x"][i], 4., 64)
            np.testing.assert_allclose(abs(d["D"][i]), D64, atol=1e-10, rtol=0.)
        self.assertEqual(rows[100]["inside"], 128)
        self.assertEqual(rows[-1]["inside"], 0)


if __name__ == "__main__":
    unittest.main()
