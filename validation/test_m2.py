import unittest
import numpy as np

from experiments.m2 import ball, metrics, WALL
from experiments.m2_controls import stage, false_positives
from solver.ensemble import simulate


class Controls(unittest.TestCase):
    def test_flat_control(self):
        z, _ = ball(16)
        for g in (-.02, 0., .02):
            d = simulate(z, np.linspace(0, 12, 13), g=g, wall=None, dt=.025)
            self.assertLess(np.ptp(d["H"]), 1e-9)
            self.assertTrue((d["R"] == 1).all() and (d["work"] == 0).all())

    def test_total_momentum_exclusion(self):
        for g in (-.02, 0., .02):
            z, tags = ball(32, profile="aligned")
            d = simulate(z, np.linspace(0, 36, 361), g=g, wall=WALL, dt=.025)
            row = metrics(z, tags, d, g, .025, "aligned", 211)
            self.assertTrue(row["all_deep_excluded"])
            self.assertLess(row["deep_J_used_max"], row["deep_J_budget"])
            if g == 0:
                self.assertEqual(row["deep"], 0)
            else:
                self.assertGreater(row["deep"], 0)
            self.assertLess(row["deep"], 32)

    def test_chart_restart_and_work(self):
        z, _ = ball(16)
        for g in (-.02, .02):
            full = simulate(z, [0., 36.], g=g, dt=.025)
            split, row = stage(z, g, g)
            self.assertLess(row["balance_per_particle"], 1.e-8)
            np.testing.assert_allclose(full["x"][-1]-4*WALL.v, split["x"][-1], atol=1e-9)
            np.testing.assert_allclose(full["j"][-1], split["j"][-1], atol=1e-9)
            _, switched = stage(z, g, 0.)
            self.assertGreater(abs(switched["jump_per_particle"]), 1.e-5)
            self.assertLess(switched["balance_per_particle"], 1.e-8)

    def test_finite_screen_is_not_asymptotic(self):
        cases = list(false_positives())
        self.assertEqual(len(cases), 3)
        self.assertTrue(all(4 < r["turn_xi"] < 10 for r in cases))


if __name__ == "__main__":
    unittest.main()
