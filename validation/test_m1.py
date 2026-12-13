"""Run with python -m unittest discover -s validation -v."""

import unittest
from math import hypot, sqrt, tanh

import numpy as np

from experiments.run import (coordinate_checks, disk_cases, null_integrals,
                             plane_case, refinement, uniform_checks)
from solver.dynamics import Initial, evolve, samples
from solver.geometry import Disk, Plane, Uniform
from solver.scattering import detector_px, observe, predict


class Geometry(unittest.TestCase):
    def test_partials_are_partial_not_total(self):
        cases = [(Plane(-.6), (1., -.25, .5)), (Uniform(), (8.3, .2, .2)),
                 (Disk(), (5., 5.4, 7.2))]
        h = 1.e-5
        for field, point in cases:
            p = np.array(point)
            exact = field(*p)[1:]
            diff = [(field(*(p+e))[0]-field(*(p-e))[0])/(2*h) for e in np.eye(3)*h]
            np.testing.assert_allclose(exact, diff, atol=2.e-9, rtol=1.e-8)

    def test_domain(self):
        for constructor in [lambda: Plane(1.), lambda: Plane(-1.), lambda: Plane(r=0),
                            lambda: Disk(a=.5), lambda: Disk(u=0), lambda: Uniform(width=0),
                            lambda: Initial(j=np.nan), lambda: evolve(Plane(), Initial(), 0),
                            lambda: predict(Disk(), Initial())]:
            with self.assertRaises((ValueError, TypeError)):
                constructor()

    def test_disk_center_and_edges(self):
        w = Disk()
        for t in (0., 10., 30.):
            self.assertEqual(w(t, 0., 0.), (w.r, 0., 0., 0.))
            self.assertEqual(w(t, w.a+w.u*t-1, 0.), (w.r, 0., 0., 0.))
            self.assertEqual(w(t, w.a+w.u*t+1, 0.), (1., 0., 0., 0.))

    def test_zero_mode_free_motion_even_at_small_positive_radius(self):
        init = Initial(j=0., py=.3)
        for field in (Plane(-.5), Uniform(), Disk(), Disk(r=1.e-155)):
            d = samples(evolve(field, init, 32.), field, init)
            dtau = d["t"]/hypot(1., init.px, init.py)
            np.testing.assert_allclose(d["x"], init.x+init.px*dtau, atol=1.e-11)
            np.testing.assert_allclose(d["y"], init.y+init.py*dtau, atol=1.e-11)
            self.assertTrue(np.all(d["work"] == 0))
        self.assertEqual(predict(Plane(r=1.e-155), init).outcome, "transmit")

    def test_uniform_against_quadrature(self):
        for r in uniform_checks():
            self.assertLess(max(r["xy_error"], r["theta_error"], r["work_error"]), 1.e-8)
            self.assertEqual(r["dE"] > 0, r["j"] != 0)

    def test_affine_vs_hamilton(self):
        for row in coordinate_checks():
            for k in ("x", "y", "theta", "px"):
                self.assertLess(row[k], 2.e-8, row)

    def test_null_energy_obstruction(self):
        rows = list(null_integrals())
        for r in rows:
            self.assertLess(r["int_Ric_kk"], 0.)
            self.assertLess(r["abs_diff"], 1.e-10)
            self.assertAlmostEqual(r["int_Ric_kk"]/(1-r["v"]), rows[1]["int_Ric_kk"])


class Planar(unittest.TestCase):
    def test_reproduce_static_benchmark(self):
        for j, expected in [(0., None), (.02, None), (.1, .0995037189156743),
                            (.5, .4472135859377784)]:
            row = plane_case(0., j)
            self.assertLess(row["drift"], 1.e-9)
            self.assertLess(row["time_error"], 1.e-8)
            if expected is None:
                self.assertEqual(row["observed"], "transmit")
            else:
                self.assertEqual(row["observed"], "reflect")
                self.assertAlmostEqual(row["turn_R"], expected, places=9)

    def test_motion_relative_to_front(self):
        for v, j, label, sign in [(-.6, .1, "transmit", -1), (.6, .5, "reflect", 1),
                                  (-.45, .1, "reflect", -1)]:
            r = plane_case(v, j)
            self.assertEqual(r["observed"], label)
            self.assertGreater(r["px_end"]*sign, 0.)
            self.assertAlmostEqual(r["dE"], v*(r["px_end"]-1), places=9)
            self.assertLess(r["px_error"], 1.e-8)
            self.assertLess(r["time_error"], 1.e-8)

    def test_momentum_sign_and_angle(self):
        i, k, w = Initial(j=.1), Initial(j=-.1), Plane(-.6)
        t = np.linspace(0, 20, 101)
        d, e = [samples(evolve(w, a, 20.), w, a, t) for a in (i, k)]
        for key in ("x", "y", "px", "E"):
            np.testing.assert_allclose(d[key], e[key], atol=1.e-10)
        np.testing.assert_allclose(d["theta"], -e["theta"], atol=1.e-10)

    def test_critical_and_timeout(self):
        i = Initial()
        vc = predict(Plane(), i).critical_v
        self.assertAlmostEqual(vc, -.5081329328331388, places=11)
        for eps, expected in [(-1.e-6, "transmit"), (0., "critical"), (1.e-6, "reflect")]:
            w = Plane(vc+eps)
            self.assertEqual(predict(w, i).outcome, expected)
            self.assertEqual(observe(w, i, duration=100.)[0], "unresolved")

    def test_no_incidence_and_detector_in_tail(self):
        i = Initial()
        self.assertEqual(observe(Plane(.8), i), ("not_incident", None))
        self.assertEqual(predict(Plane(.8), i).outcome, "not_incident")
        # A particle can cross xi=0 yet reflect at xi=1.45.
        self.assertEqual(observe(Plane(), i, detector=0.)[0], "unresolved")
        with self.assertRaises(ValueError):
            detector_px(Plane(), i, 3.)

    def test_finite_start_and_width(self):
        for L in (.25, 1., 3.):
            w, i = Plane(width=L), Initial(x=-.25*L, j=.2, py=.4)
            Ri = .05+.95*(1-tanh(-.25))/2
            expected = .2/sqrt(1+(.2/Ri)**2)
            theory = predict(w, i)
            self.assertAlmostEqual(theory.turn_R, expected, places=11)
            label, sol = observe(w, i)
            self.assertEqual(label, "reflect")
            self.assertAlmostEqual(sol.y_events[0][0, 0], theory.turn_xi, places=8)

    def test_refinement_trend(self):
        errors = [r["px_error"] for r in refinement()]
        self.assertLess(errors[-1], 1.e-9)
        self.assertLess(errors[-2], errors[0]*1.e-4)


class Radial(unittest.TestCase):
    def test_balance_bounds_and_threshold(self):
        u, r = .6, .05
        jc = u*r/sqrt(1-u*u-r*r)
        self.assertLess(.0375, jc)
        self.assertLess(jc, .0376)
        for row in disk_cases():
            self.assertLess(row["work_error"], 1.e-8)
            self.assertLess(row["ell_error"], 1.e-8)
            self.assertLess(row["C_max_rise"], 1.e-8)
            self.assertGreaterEqual(row["R_min"]+1.e-8, row["R_bound"])
            if row["py"] == 0:
                self.assertAlmostEqual(row["C_drop"], 0., places=8)
                label = "entered" if row["j"] < jc else "turned_outside"
                self.assertEqual(row["observation"], label)
            else:
                self.assertGreater(row["C_drop"], .001)

    def test_rotate_initial_state(self):
        w, t = Disk(), np.linspace(0, 35, 120)
        a, b = Initial(x=14., px=0., py=.25, j=.05), Initial(x=0., y=14., px=-.25, j=.05)
        d, e = [samples(evolve(w, i, 35.), w, i, t) for i in (a, b)]
        np.testing.assert_allclose(d["x"], e["y"], atol=1.e-8)
        np.testing.assert_allclose(d["y"], -e["x"], atol=1.e-8)
        np.testing.assert_allclose(d["R"], e["R"], atol=1.e-8)


if __name__ == "__main__":
    unittest.main()
