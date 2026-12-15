"""Substantive mathematical, multiplicity, zero-mode and ODE cross-checks."""
from math import exp, log, pi, sqrt
import unittest

import mpmath as mp
import numpy as np
from scipy.special import gammaln

from solver import quench_state_transfer as qs


class QuenchStateTransfer(unittest.TestCase):
    def test_bessel_connection_phase_and_wronskian(self):
        for rate, mode in ((.5, 1), (1., 2), (3., 1), (10., 1)):
            for mu in (.2, 1., 7.):
                formula = qs.coefficients(mode, rate, mu)
                for z in (.01, 1., 12.):
                    u, up = qs.exact_mode(z * rate, rate, mode, basis="in", mu=mu)
                    v, vp = qs.exact_mode(z * rate, rate, mode)
                    A, B = qs.project_to_out(u, up, v, vp)
                    self.assertLess(abs(A - formula["A"]), 5e-14)
                    self.assertLess(abs(B - formula["B"]), 5e-14)
                    self.assertLess(abs(u * up.conjugate() - up * u.conjugate() - 1j), 5e-14)
                    self.assertLess(abs(v * vp.conjugate() - vp * v.conjugate() - 1j), 5e-14)
                    self.assertLess(abs(abs(A) ** 2 - abs(B) ** 2 - 1), 5e-14)
        with self.assertRaises(ValueError):
            qs.coefficients(0, 1)
        with self.assertRaises(ValueError):
            qs.exact_mode(1, 1, 0, basis="in")

    def test_independent_ode_and_small_z_initialization(self):
        for rate, mode in ((.5, 1), (1., 5), (2., 1), (5., 1)):
            series = qs.in_series(.001 * rate, rate, mode)
            exact = qs.exact_mode(.001 * rate, rate, mode, basis="in")
            self.assertLess(max(abs(a - b) for a, b in zip(series, exact)), 3e-14)
            result = qs.ode_bogoliubov(mode, rate)
            self.assertLess(result["A_absolute_error"], 3e-10)
            self.assertLess(result["B_absolute_error"], 3e-10)
            self.assertLess(result["occupation_absolute_error"], 3e-10)
            self.assertLess(result["wronskian_error"], 3e-10)

    def test_real_field_two_oscillator_counting(self):
        for rate in (.5, 3., 20.):
            row = qs.coefficients(1, rate)
            q, N = row["q"], row["occupation"]
            r = np.arange(1000, dtype=float)
            central = np.exp(gammaln(2 * r + 1) - 2 * gammaln(r + 1) - 2 * r * log(2))
            one_real = sqrt(1 - q) * central * q ** r
            pair = (1 - q) * q ** r
            self.assertLess(abs(one_real.sum() - 1), 2e-14)
            self.assertLess(abs((2 * r * one_real).sum() - N), 1e-13)
            self.assertLess(abs(pair.sum() - 1), 2e-14)
            self.assertLess(abs((2 * r * pair).sum() - 2 * N), 2e-13)
            self.assertAlmostEqual(row["real_vacuum_probability"] ** 2,
                                   row["pair_vacuum_probability"], places=14)

    def test_euler_analytic_tail_modular_identity_and_length_limit(self):
        with mp.workdps(70):
            for rate in (.5, 1., 4., 20.):
                q = mp.exp(-2 * mp.pi / rate)
                actual = mp.log(mp.qp(q, q))
                for terms in (0, 1, 4, 9):
                    row = qs.log_product_bounds(rate, terms)
                    # The proof bounds the series tail. These margins only
                    # allow ordinary binary64 evaluation of that proof.
                    eps = 1e-13 * max(1., abs(float(actual)))
                    self.assertLessEqual(row["log_lower"] - eps, actual)
                    self.assertGreaterEqual(row["log_upper"] + eps, actual)
            for rate in (.1, 1., 2., 10., 100., 1000.):
                direct = qs.vacuum_product(rate, modular=False)
                modular = qs.vacuum_product(rate)
                self.assertLess(abs(direct["log_probability"] - modular["log_probability"]),
                                2e-12 * max(1, abs(direct["log_probability"])))
                self.assertLessEqual(modular["omitted_tail_upper"], 1.0001e-14)
        for rate in (.5, 1., 2.):
            row = qs.circle_vacuum(2 * pi * 10000, rate)
            self.assertLess(abs(row["log_probability_per_length"] + rate / 24), 1e-4)

    def test_zero_mode_finite_initial_ground_and_asymptotics(self):
        for z in (.001, .1, 1., 10.):
            row = qs.zero_mode_ground(z, 1.)
            self.assertLess(abs(abs(row["B"]) ** 2 - row["occupation"]),
                            5e-13 * (1 + row["occupation"]))
            self.assertLess(row["wronskian_error"], 2e-13)
            result = qs.ode_bogoliubov(0, 1., z_initial=z, z_final=40.,
                                      initial_kind="finite_ground")
            self.assertLess(result["occupation_absolute_error"],
                            1e-10 * (1 + result["expected_occupation"]))
        low = qs.zero_mode_ground(1e-7, 1.)
        self.assertLess(abs(low["occupation"] * 2 * pi * 1e-7 - 1), 4e-7)
        self.assertLess(abs(low["vacuum_probability"] / sqrt(2 * pi * 1e-7) - 1), 2e-7)
        high = qs.zero_mode_ground(1e3, 1.)
        self.assertLess(abs(high["occupation"] * 16e6 - 1), 6e-7)
        finite = qs.finite_ground(1, 1e-5, 2.)
        thermal = qs.coefficients(1, 2.)
        self.assertLess(abs(finite["occupation"] - thermal["occupation"]), 1e-10)

    def test_fermion_whittaker_ode_and_no_probability_cancellation(self):
        for rate, mode in ((1., .5), (2., 1.), (5., 1.), (.5, 2.)):
            row = qs.fermion_ode_check(mode, rate)
            self.assertLess(row["occupation_absolute_error"],
                            row["finite_initial_probability_error_bound"] + 1e-10)
            self.assertLess(row["norm_error"], 2e-10)
            self.assertLess(row["out_norm_error"], 2e-14)
        for rate in (.5, 2., 10.):
            row = qs.auxiliary_multiplet_product(rate)
            direct_fermion = sum(-np.log1p(exp(-2 * pi * n / rate)) for n in range(1, 500))
            self.assertLess(abs(row["fermion_log_probability"] - direct_fermion), 2e-13)
            self.assertLess(row["combined_log_probability"], row["boson_log_probability"])

    def test_common_finite_ground_tail_is_not_the_in_vacuum_prescription(self):
        from solver.worldsheet_quench_bounds import TAIL_CONSTANT, residual_integral

        for mass in (.01, 1., 10.):
            rate = 1.
            for n in (1, 5, 20, 50):
                exact = qs.finite_ground(n, mass, rate)["occupation"]
                I = residual_integral(mass, rate, n)
                omega = np.hypot(n, mass)
                epsilon = rate * mass * mass / omega ** 3
                bound = (np.expm1(I) + epsilon * np.exp(I) / 4) ** 2
                self.assertLessEqual(exact, bound * (1 + 1e-10))
                uniform = ((TAIL_CONSTANT + .25) * rate / n
                           * exp(TAIL_CONSTANT * rate / n)) ** 2
                self.assertLessEqual(bound, uniform * (1 + 1e-14))
            short = qs.finite_circle_probability(mass, rate, terms=8)
            longer = qs.finite_circle_probability(mass, rate, terms=24)
            self.assertLessEqual(short["log_probability_lower"], longer["log_probability_upper"])
            self.assertGreaterEqual(short["log_probability_upper"] + 1e-14,
                                    longer["log_probability_upper"])


if __name__ == "__main__":
    unittest.main()
