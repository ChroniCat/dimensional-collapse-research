"""M2 regression checks, including an independent scalar Hamiltonian."""

from itertools import combinations
from math import cos, exp, hypot
import unittest

import numpy as np

from solver.dynamics import Initial, evolve, samples
from solver.ensemble import _rates, simulate
from solver.geometry import Disk, Plane


def scalar_hamiltonian(t, z, wall, g, sigma):
    """Direct i<j sum with scalar geometry, no matrix or rate routines."""
    radii = [wall(t, x, y)[0] for x, y, *_ in z]
    total = sum(hypot(1., px, py, j/r)
                for (_, _, _, px, py, j), r in zip(z, radii))
    for i, k in combinations(range(len(z)), 2):
        dx, dy, delta = z[i, :3]-z[k, :3]
        d2 = dx*dx + dy*dy + 2*radii[i]*radii[k]*(1-cos(delta))
        total += g/len(z)*exp(-d2/(2*sigma**2))
    return total


class Ensemble(unittest.TestCase):
    def setUp(self):
        self.z = np.array([[-2., .05, -.3, .9, .05, .025],
                           [-2., -.1, .1, 1., 0., .04],
                           [-2.1, .1, .25, .95, -.05, -.17],
                           [-1.9, -.05, -.05, .97, .05, .15]])
        self.w = Plane(v=-.6)

    def test_gradient_and_power_in_transition(self):
        # The packet is centered in the moving wall where the R' terms matter.
        t, eps = 3.3, 1.e-5
        z = self.z
        for g in (-.25, .25):
            args = self.w, g, .35
            dz, power, _, E, U = _rates(t, z, *args)
            H = scalar_hamiltonian(t, z, *args)
            self.assertAlmostEqual(H, E.sum()+U, places=12)
            grad = np.empty_like(z)
            for ix in np.ndindex(z.shape):
                delta = np.zeros_like(z)
                delta[ix] = eps
                grad[ix] = (scalar_hamiltonian(t, z+delta, *args)
                            - scalar_hamiltonian(t, z-delta, *args))/(2*eps)
            np.testing.assert_allclose(dz[:, :3], grad[:, 3:], rtol=0., atol=2.e-9)
            np.testing.assert_allclose(dz[:, 3:], -grad[:, :3], rtol=0., atol=2.e-9)
            dHdt = (scalar_hamiltonian(t+eps, z, *args)
                    - scalar_hamiltonian(t-eps, z, *args))/(2*eps)
            self.assertAlmostEqual(power, dHdt, places=8)

    def test_symmetries_and_torque_exchange(self):
        z, t = self.z, 2.5
        args = self.w, .4, .5
        dz, power, *_ = _rates(t, z, *args)
        self.assertGreater(np.max(abs(dz[:, 5])), 1.e-3)
        self.assertAlmostEqual(sum(dz[:, 5]), 0., places=12)
        self.assertAlmostEqual(sum(dz[:, 4]), 0., places=12)
        self.assertAlmostEqual(self.w.v * sum(dz[:, 3]), power, places=12)
        # Relabel particles, translate y, shift all angles and change one winding.
        transformed = z[::-1].copy()
        transformed[:, 1] += 4.
        transformed[:, 2] += 1.3
        transformed[0, 2] += 2*np.pi
        alt = _rates(t, transformed, *args)[0]
        np.testing.assert_allclose(dz, alt[::-1], rtol=0., atol=1.e-13)

    def test_free_limit_vs_m1(self):
        times = np.linspace(0., 10., 51)
        d = simulate(self.z, times, dt=.0125)
        for n, (x, y, theta, px, py, j) in enumerate(self.z):
            particle = Initial(x=x, y=y, theta=theta, px=px, py=py, j=j)
            trajectory = evolve(self.w, particle, times[-1])
            alt = samples(trajectory, self.w, particle, times)
            for key in ("x", "y", "theta", "px", "py", "R", "E"):
                np.testing.assert_allclose(d[key][:, n], alt[key], rtol=0., atol=3.e-8)
        self.assertTrue((d["U"] == 0).all())
        # Low |J| continues into the small-radius side, high |J| turns back.
        self.assertGreater(d["px"][-1, 0]/d["E"][-1, 0], self.w.v)
        self.assertLess(d["px"][-1, 2]/d["E"][-1, 2], self.w.v)

    def test_one_particle_no_self_interaction(self):
        a = simulate(self.z[:1], [0., .1, 1.], g=0.)
        b = simulate(self.z[:1], [0., .1, 1.], g=15.)
        for key in a:
            np.testing.assert_array_equal(a[key], b[key])

    def test_direction_and_normalization(self):
        z = np.array([[0., -.2, 0., 0., 0., 0.], [0., .2, 0., 0., 0., 0.]])
        for g in (.4, -.4):
            dz, _, _, _, U = _rates(0., z, self.w, g, .4)
            self.assertAlmostEqual(U, g/2*exp(-.5), places=13)
            self.assertAlmostEqual(dz[1, 4], U/.4, places=13)
            self.assertAlmostEqual(dz[0, 4], -U/.4, places=13)
            doubled = _rates(0., np.tile(z, (2, 1)), self.w, g, .4)[0]
            np.testing.assert_allclose(doubled, np.tile(dz, (2, 1)), atol=1.e-13)

    def test_signed_coupling_and_refinement(self):
        times = np.linspace(0., 10., 51)
        for g in (-.25, .25):
            errors, end = [], []
            for dt in (.05, .025, .0125):
                d = simulate(self.z, times, g=g, dt=dt)
                errors.append(max(abs(d["K"]-d["K"][0])))
                end.append(np.array([d[k][-1] for k in ("x", "y", "theta", "px", "py", "j")]))
            self.assertLess(errors[-1], errors[0]/50)
            self.assertLess(np.max(abs(end[1]-end[2])), np.max(abs(end[0]-end[1]))/6)
            self.assertLess(max(abs(d["H"]-d["H"][0]-d["work"])), 5.e-8)
            for key in ("j", "py"):
                self.assertLess(np.ptp(d[key].sum(axis=1)), 1.e-12)

    def test_static_energy(self):
        d = simulate(self.z, np.linspace(0., 6., 31), wall=Plane(), g=.3, dt=.02)
        self.assertTrue((d["work"] == 0).all())
        self.assertLess(np.ptp(d["H"]), 1.e-7)

    def test_parameters(self):
        z = self.z
        for bad in [z[:0], z[0], z[:, :4], z*np.nan]:
            with self.assertRaises(ValueError):
                simulate(bad, [0., 1.])
        for times in ([], [.1], [0., 2., 2.], [0., np.nan]):
            with self.assertRaises(ValueError):
                simulate(z, times)
        for kw in (dict(dt=0.), dict(sigma=0.), dict(g=np.inf)):
            with self.assertRaises(ValueError):
                simulate(z, [0., 1.], **kw)
        with self.assertRaises(TypeError):
            simulate(z, [0.], wall=Disk())


if __name__ == "__main__":
    unittest.main()
