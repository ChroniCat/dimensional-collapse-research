"""Independent spherical limits, polar momenta and Hamiltonian checks."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from experiments.pulse import fields, trace
from experiments.pulse_cloud import TIMES, cloud
from experiments.warm import stream, summarize, audit, prepare, equations, axis_shift


class Warm(unittest.TestCase):
    def test_launch(self):
        data, J, tags = prepare(64, 4., .01, .001)
        x, y, p, q, z, _ = data
        _, H, L, R, E = equations(-5., data, J, 4.)
        np.testing.assert_allclose((x*p+y*q), 0., atol=1e-15)
        np.testing.assert_allclose(L*R/np.hypot(x, y), np.repeat([.01, -.01], 64))
        np.testing.assert_allclose(E**2, 1+.01**2+(J/R)**2)
        np.testing.assert_allclose(J[:64], -J[64:])
        np.testing.assert_allclose(L[:64], -L[64:])

    def test_cold_limit_across_axis(self):
        old = cloud(32)
        d = stream(32, 4., 0., 0.)
        np.testing.assert_allclose(d["D"][:, :32], abs(old["D"]), atol=2e-9)
        np.testing.assert_allclose(d["x"][:, :32], old["x"]*np.cos(old["phi"]), atol=2e-10)
        np.testing.assert_allclose(d["R"][:, :32]*d["angle"][:, :32], old["arc"], atol=2e-10)

    def test_flat(self):
        q, J, _ = prepare(32, 0., .2, .3)
        d = stream(32, 0., .2, .3, step=.4)
        dt = (TIMES+5.)[:, None]/d["E"][0]
        for k, x0, p in zip(("x", "y", "angle"), q[[0, 1, 4]], [q[2], q[3], J]):
            np.testing.assert_allclose(d[k], x0+dt*p, atol=3e-14)

    def test_axis(self):
        self.assertAlmostEqual(axis_shift(.001), trace(4., .001, 0.)["theta"][500], places=9)
        self.assertLess(abs(axis_shift(1e-8)*1e8/axis_shift(None)-1), 1e-12)
        state = np.zeros((6, 2))
        rhs, *_ = equations(0., state, np.array([0., .001]), 4.)
        np.testing.assert_array_equal(rhs[:4], np.zeros((4, 2)))

    def test_polar_equations(self):
        # Independent nonzero-L test with fixed angular momentum in polar coordinates.
        initial, J, _ = prepare(8, 4., .08, .001)
        j = J[0]
        x, y, px, py, z = initial[:5, 0]
        L = x*py-y*px
        def rhs(t, v):
            r, p, phi, angle = v
            psi, g, pt, pr, gt, gr = fields(t, r, 4.)
            angular = (L*np.exp(g)/r)**2
            q2 = (j*np.exp(-psi))**2
            N2 = np.exp(2*(g-psi))
            H = np.sqrt(p*p+angular+N2*(1+q2))
            return np.array([p, angular*(1/r-gr)-N2*((gr-pr)*(1+q2)-pr*q2),
                             angular/L, N2*j*np.exp(-2*psi)])/H
        sol = solve_ivp(rhs, (-5., 5.), [np.hypot(x, y), 0., np.arctan2(y, x), z],
                        method="RK45", rtol=2e-11, atol=1e-13, t_eval=TIMES)
        self.assertTrue(sol.success)
        r, _, phi, a = sol.y
        d = stream(8, 4., .08, .001)
        for k, ref in [("x", r*np.cos(phi)), ("y", r*np.sin(phi)), ("angle", a)]:
            np.testing.assert_allclose(d[k][:, 0], ref, atol=5e-8, rtol=0.)
        self.assertLess(max(audit(d).values()), 1e-9)
        self.assertGreater(list(summarize(d))[100]['full_turn'], .5)


if __name__ == '__main__':
    unittest.main()
