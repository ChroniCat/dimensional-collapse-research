"""Validate a complete set of M1 CSV tables, including long critical runs."""

import argparse
from collections import Counter
import csv
from math import isfinite
from pathlib import Path


def require(ok, why):
    if not ok:
        raise ValueError(why)


def audit(folder):
    def read(name, count):
        with (folder / (name + ".csv")).open(encoding="utf-8") as fp:
            rows = list(csv.DictReader(fp))
        require(len(rows) == count, f"Unexpected row count: {name}")
        return rows

    def check(rows, key, limit, optional=False):
        errors = [abs(float(r[key])) for r in rows if not optional or r[key]]
        require(errors and all(isfinite(e) and e < limit for e in errors),
                f"Missing or excessive {key} residual, limit {limit}")
        print(f"max {key}: {max(errors):.6g}")

    grid = read("scan", 285)
    expected = {(k/20, n/100) for k in range(-16, 13, 2) for n in range(19)}
    require({(float(r["v"]), float(r["j"])) for r in grid} == expected, "Grid changed")
    require(Counter(r["observed"] for r in grid) == {"reflect": 176, "transmit": 109},
            "Grid outcomes changed")
    for row in grid + read("examples", 7):
        require(row["prediction"] == row["observed"], f"Outcome mismatch: {row}")
        if row["observed"] == "reflect":
            require(row["turn_R"] and row["turn_error"], f"Missing turning point: {row}")
    check(grid, "drift", 1e-8)
    check(grid, "turn_error", 1e-8, optional=True)
    check(grid, "time_error", 1e-5)
    check(grid, "px_error", 1e-8)

    short, long = read("critical", 5), read("critical_long", 5)
    require(all(r["observed"] == "unresolved" for r in short), "Short-run false decision")
    labels = ["transmit", "transmit", "critical", "reflect", "reflect"]
    for a, b, theory in zip(short, long, labels):
        require(a["v"] == b["v"] and a["prediction"] == b["prediction"] == theory,
                "Inconsistent critical inputs")
        if theory == "critical":
            require(b["observed"] == "unresolved", "Critical false decision")
        else:
            require(b["observed"] == theory, "Critical neighbor misclassified")
            require(float(b["time_error"]) / float(b["t_end"]) < 1e-6, "Flight time drift")
    for key in ("x", "y", "theta", "px"):
        check(read("affine", 6), key, 2e-8)
    for key in ("xy_error", "theta_error", "work_error"):
        check(read("uniform", 4), key, 1e-8)
    disk = read("disk", 9)
    for key in ("C_max_rise", "ell_error", "work_error"):
        check(disk, key, 1e-8)
    require(all(float(r["R_min"])+1e-8 >= float(r["R_bound"]) for r in disk),
            "Radial reachability violated")
    require([r["observation"] for r in disk[2:4]] == ["entered", "turned_outside"],
            "Radial split changed")
    require(all(float(r["int_Ric_kk"]) < 0 for r in read("null", 3)), "ANEC sign")
    check(read("null", 3), "abs_diff", 1e-10)
    steps = read("convergence", 5)
    require(float(steps[-2]["px_error"]) < float(steps[0]["px_error"])*1e-4,
            "Step refinement failed")
    print("M1 table checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, default=Path("results"), nargs="?")
    audit(parser.parse_args().folder)
