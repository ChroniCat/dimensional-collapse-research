"""Reproduce state-specific auxiliary Fock results and independent ODE checks."""
from __future__ import annotations

import argparse
import csv
from math import pi
from pathlib import Path

import numpy as np

from solver import quench_state_transfer as qs


def write_rows(name, rows, output=None):
    folder = Path(output) if output is not None else Path(__file__).resolve().parents[1] / "results"
    folder.mkdir(parents=True, exist_ok=True)
    destination = folder / name
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def run(output=None):
    counts = {}
    rows = []
    for rate in (.25, .5, 1., 2., 5., 10., 20.):
        for mode in (1, 2, 3, 5, 8):
            row = qs.coefficients(mode, rate)
            u, v = qs.exact_mode(3 * rate, rate, mode, basis="in")
            out, outp = qs.exact_mode(3 * rate, rate, mode)
            A, B = qs.project_to_out(u, v, out, outp)
            rows.append({"rate": rate, "mode": mode, "nu": row["nu"],
                         "occupation": row["occupation"],
                         "real_vacuum_probability": row["real_vacuum_probability"],
                         "pair_vacuum_probability": row["pair_vacuum_probability"],
                         "A_reference_error": abs(A - row["A"]),
                         "B_reference_error": abs(B - row["B"]),
                         "out_wronskian_error": abs(out * outp.conjugate()
                                                    - outp * out.conjugate() - 1j)})
    counts["modes"] = write_rows("quench_state_modes.csv", rows, output)

    rows = []
    for rate in (.1, .25, .5, 1., 2., 3., 5., 10., 20., 50., 100., 200., 1000.):
        row = qs.vacuum_product(rate)
        direct = qs.vacuum_product(rate, modular=False)
        multiplet = qs.auxiliary_multiplet_product(rate)
        row["direct_log_probability"] = direct["log_probability"]
        row["modular_direct_error"] = abs(row["log_probability"] - direct["log_probability"])
        row["fermion_log_probability"] = multiplet["fermion_log_probability"]
        row["auxiliary_combined_log_probability"] = multiplet["combined_log_probability"]
        rows.append(row)
    counts["products"] = write_rows("quench_state_products.csv", rows, output)

    rows = []
    for z in np.geomspace(1e-7, 1e3, 41):
        row = qs.zero_mode_ground(z, 1.)
        rows.append({key: value for key, value in row.items() if key not in ("A", "B")})
    counts["zero"] = write_rows("quench_state_zero.csv", rows, output)

    rows = []
    for rate in (.5, 1., 2., 5.):
        for mode in (1, 2, 5):
            rows.append(qs.ode_bogoliubov(mode, rate))
    for z in (.001, .01, .1, 1., 10.):
        rows.append(qs.ode_bogoliubov(0, 1., z_initial=z, z_final=40.,
                                     initial_kind="finite_ground"))
    counts["ode"] = write_rows("quench_state_ode.csv", rows, output)

    rows = [qs.circle_vacuum(2 * pi * radius, rate)
            for rate in (.5, 1., 2.) for radius in (1., 2., 5., 10., 20., 50., 100., 500., 2000.)]
    counts["lengths"] = write_rows("quench_state_lengths.csv", rows, output)

    rows = [qs.fermion_ode_check(mode, rate)
            for rate in (.5, 1., 2., 5.) for mode in (.5, 1., 2.)]
    counts["fermion"] = write_rows("quench_state_fermion.csv", rows, output)

    rows = [qs.finite_circle_probability(rate * z, rate)
            for rate in (.5, 1., 2.) for z in (.001, .1, 1., 10.)]
    counts["finite"] = write_rows("quench_state_finite.csv", rows, output)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Output directory; defaults to repository results")
    args = parser.parse_args()
    counts = run(args.output)
    print("quench_state rows:", counts, "total", sum(counts.values()))


if __name__ == "__main__":
    main()
