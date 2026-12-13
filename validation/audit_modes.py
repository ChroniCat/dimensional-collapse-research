"""Check the exterior scalar tables without rerunning the wave propagator."""

import argparse
import csv
from itertools import product
from math import expm1, hypot, isclose, isfinite, log, pi, sinh
from pathlib import Path

from validation.audit import require


def read(folder, name, schema, keys, grid):
    with (folder/("modes_"+name+".csv")).open(encoding="utf-8") as fh:
        table = csv.DictReader(fh)
        require(table.fieldnames == schema.split(), name+" schema")
        rows = {}
        for row in table:
            require(None not in row and all(row.values()), name+" missing/extra data")
            item = {k: (v if k in ("profile", "state") else float(v)) for k, v in row.items()}
            require(all(isfinite(v) for v in item.values() if isinstance(v, float)), name+" finite")
            ident = tuple(item[k] for k in keys.split())
            require(ident not in rows, name+" repeated point")
            rows[ident] = item
    require(set(rows) == set(grid), name+" parameter grid")
    return rows


def audit(folder):
    folder = Path(folder)
    runs = list(product(("thick", "normal"), (0, 1), (0, 1, 2), (.25, 1., 4.)))
    runs.extend([("normal", 0, 8, 1), ("normal", 0, 16, 1)])
    radii = (.9, .1, .05)
    radial = read(folder, "radial",
                  "profile m n k r b barrier log10_weight phase background_error",
                  "profile m n k r", [(*run, r) for run in runs for r in radii])
    for p, m, n, k in runs:
        lines = [radial[(p, m, n, k, r)] for r in radii]
        for r, row in zip(radii, lines):
            base = radial[(p, 0, 0, 1, r)]
            b = row["b"]
            require(b == base["b"] and b > .32, "common observation surface")
            z = 1/hypot(1., b)
            if p == "normal":
                f = 60*z**4/(z*z+1e-8)**1.75
                nu = .5+3.5/(1+1e8*z*z)
            else:
                f = 100*z*(z/(z+.0001))**7
                nu = 1+7/(1+10000*z)
            Q = (3+(3-nu*(1-z*z))*f)/4
            W = b*b*(Q+m*m/r**2+n*n/r**4)
            require(isclose(row["barrier"], W, rel_tol=2e-10), "radial potential")
            require(row["phase"] == lines[0]["phase"] and abs(row["phase"]) <= pi,
                    "reflection phase")
            require(0 <= row["background_error"] < 1e-9, "geometry reconstruction")
            if n and k <= 12*n:
                bound = (log(6*k*k/n**2)+1.04*k-58*n)/log(10.)
                require(row["log10_weight"] <= bound, "analytic attenuation bound")
        if n:
            require(lines[0]["log10_weight"] < lines[1]["log10_weight"] <
                    lines[2]["log10_weight"], "forbidden-region monotonicity")
    reference = {"thick": (-1.3947, -89.93087, -179.29348),
                 "normal": (-1.31723, -103.37522, -206.12291, -821.46198, -1641.42184)}
    for p, values in reference.items():
        for n, expected in zip((0, 1, 2, 8, 16), values):
            got = radial[(p, 0, n, 1, .05)]["log10_weight"]
            require(abs(got-expected) < 1e-4, "representative weight")
    refs = [(14., -15., 2e-9), (19., -22., 8e-13)]
    checks = read(folder, "checks",
                  "profile m n k q_outer q_inner rtol max_log10_change phase_change",
                  "profile m n k q_outer q_inner rtol",
                  [(*run, *ref) for run in runs if run[1] == 0 and run[3] == 1 for ref in refs])
    for row in checks.values():
        tol = 1e-7 if row["rtol"] < 1e-11 else 1e-5
        for key in ("max_log10_change", "phase_change"):
            require(0 <= row[key] < tol, "cutoff "+key)

    times = read(folder, "time", "state k ell occupation exact wronskian_error",
                 "state k ell", product(("in", "euclidean"), (.25, .5, 1., 2., 4.), (0, 1, 4, 12)))
    for (state, k, ell), row in times.items():
        ref = 1/sinh(pi*k)**2 if state == "in" else 1/expm1(2*pi*k)
        require(isclose(row["exact"], ref, rel_tol=2e-11), "time analytic")
        require(isclose(row["occupation"], ref, abs_tol=1e-15, rel_tol=1e-6), "mode occupation")
        require(0 <= row["wronskian_error"] < 1e-9, "oscillator normalization")
    print("Wall modes checked:", len(radial), "radial,", len(times), "time,", len(checks), "cutoffs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, default=Path("results"), nargs="?")
    audit(parser.parse_args().folder)
