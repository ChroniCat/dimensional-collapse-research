"""Independent CSV audit: high-precision definitions and recorded ODE errors.

This script intentionally does not import solver.quench_state_transfer.
It checks data claims, not physical string-state projection.
"""
import argparse
import csv
from math import isclose, pi
from pathlib import Path

import mpmath as mp


ROOT = Path(__file__).resolve().parents[1]


def rows(suffix, folder=None):
    directory = Path(folder) if folder is not None else ROOT / "results"
    filename = directory / f"quench_state_{suffix}.csv"
    assert b"\r" not in filename.read_bytes(), f"non-LF CSV: {filename.name}"
    with filename.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def close(actual, expected, *, atol=2e-12, rtol=2e-12):
    assert isclose(float(actual), float(expected), abs_tol=atol, rel_tol=rtol), (actual, expected)


def audit(folder=None):
    counts = {}
    with mp.workdps(80):
        records = rows("modes", folder)
        for row in records:
            nu = mp.mpf(row["mode"]) / mp.mpf(row["rate"])
            q = mp.exp(-2 * mp.pi * nu)
            close(row["occupation"], 1 / mp.expm1(2 * mp.pi * nu))
            close(row["real_vacuum_probability"], mp.sqrt(1 - q))
            close(row["pair_vacuum_probability"], 1 - q)
            assert float(row["A_reference_error"]) < 2e-12
            assert float(row["B_reference_error"]) < 2e-12
            assert float(row["out_wronskian_error"]) < 2e-12
        counts["modes"] = len(records)

        records = rows("products", folder)
        for row in records:
            rate = mp.mpf(row["rate"])
            q = mp.exp(-2 * mp.pi / rate)
            # Direct infinite q product, independent of the solver's eta shortcut.
            actual = mp.log(mp.qp(q, q))
            close(row["log_probability"], actual, atol=3e-12)
            close(row["direct_log_probability"], actual, atol=3e-12)
            lower, upper = float(row["log_lower"]), float(row["log_upper"])
            margin = 4e-12 * max(1, abs(float(actual)))
            assert lower - margin <= actual <= upper + margin
            assert float(row["omitted_tail_upper"]) <= 1.001e-14
            assert float(row["modular_direct_error"]) < 3e-11
            fermion = -mp.log(mp.qp(-q, q, maxterms=200000))
            close(row["fermion_log_probability"], fermion, atol=3e-12)
            close(row["auxiliary_combined_log_probability"], actual + fermion, atol=3e-12)
        counts["products"] = len(records)

        records = rows("zero", folder)
        for row in records:
            z = mp.mpf(row["z"])
            C = mp.sqrt(mp.pi) / 2 * mp.exp(-1j * mp.pi / 4)
            u, up = C * mp.hankel2(0, z), -C * z * mp.hankel2(1, z)
            f, fp = 1 / mp.sqrt(2 * z), -1j * mp.sqrt(z / 2)
            B = 1j * (f * up - fp * u)
            N = abs(B) ** 2
            close(row["occupation"], N, atol=3e-11, rtol=1e-10)
            close(row["vacuum_probability"], 1 / mp.sqrt(1 + N))
        counts["zero"] = len(records)

        records = rows("ode", folder)
        for row in records:
            N = float(row["expected_occupation"])
            error = float(row["occupation_absolute_error"])
            close(error, abs(float(row["ode_occupation"]) - N), atol=1e-18)
            assert error < 2e-10 * (1 + N)
            assert float(row["A_absolute_error"]) < 2e-9
            assert float(row["B_absolute_error"]) < 2e-9
            assert float(row["wronskian_error"]) < 2e-9
        counts["ode"] = len(records)

        records = rows("lengths", folder)
        for row in records:
            length, rate = mp.mpf(row["length"]), mp.mpf(row["rate"])
            effective = rate * length / (2 * mp.pi)
            q = mp.exp(-2 * mp.pi / effective)
            value = mp.log(mp.qp(q, q))
            close(row["effective_rate"], effective)
            close(row["log_probability"], value, atol=4e-12)
            close(row["log_probability_per_length"], value / length)
            close(row["limiting_log_probability_per_length"], -rate / 24)
        counts["lengths"] = len(records)

        records = rows("fermion", folder)
        for row in records:
            k, rate = mp.mpf(row["mode"]), mp.mpf(row["rate"])
            expected = 1 / (mp.exp(2 * mp.pi * k / rate) + 1)
            close(row["expected_occupation"], expected)
            assert float(row["occupation_absolute_error"]) <= (
                float(row["finite_initial_probability_error_bound"]) + 1e-10)
            assert float(row["norm_error"]) < 2e-10
            assert float(row["out_norm_error"]) < 2e-14
        counts["fermion"] = len(records)

        records = rows("finite", folder)
        for row in records:
            mass, rate = mp.mpf(row["mass_initial"]), mp.mpf(row["rate"])
            z, terms = mass / rate, int(row["terms"])
            # Direct imaginary-order Hankel Wronskians; no solver call.
            with mp.workdps(80 + int(3 * terms / rate)):
                total = mp.mpf(0)
                for n in range(terms + 1):
                    nu = mp.mpf(n) / rate
                    C = mp.sqrt(mp.pi) / (2 * mp.sqrt(rate))
                    C *= mp.exp(mp.pi * nu / 2 - 1j * mp.pi / 4)
                    order = 1j * nu
                    u = C * mp.hankel2(order, z)
                    up = C * rate * z * (mp.hankel2(order - 1, z)
                                         - mp.hankel2(order + 1, z)) / 2
                    omega = mp.sqrt(n * n + mass * mass)
                    B = 1j * (up + 1j * omega * u) / mp.sqrt(2 * omega)
                    total -= (mp.mpf('.5') if n == 0 else 1) * mp.log1p(abs(B) ** 2)
            Ctail = (1 + 2 / mp.sqrt(5)) / 6
            tail = (Ctail + mp.mpf('.25')) ** 2 * rate ** 2
            tail *= mp.exp(2 * Ctail * rate / (terms + 1)) / terms
            close(row["partial_log_probability"], total)
            close(row["tail_log_upper"], tail)
            close(row["log_probability_lower"], total - tail)
            close(row["log_probability_upper"], total)
        counts["finite"] = len(records)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, help="Input directory; defaults to repository results")
    args = parser.parse_args()
    counts = audit(args.folder)
    print("quench_state independent audit PASS:", counts, "total", sum(counts.values()))


if __name__ == "__main__":
    main()
