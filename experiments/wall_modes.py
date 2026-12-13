"""Reproduce the exterior radial spectra, regulator checks and dS2 mode choices."""

import argparse
from math import pi, remainder
from pathlib import Path

from experiments.run import write
from solver.wall_modes import radial, time_mode, radius_bounds


def run(folder):
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    values, checks = [], []
    for profile in ("thick", "normal"):
        print(profile, "exact integral limits", tuple(map(float, radius_bounds(profile))))
        cases = [(m, n, k) for m in (0., 1.) for n in (0, 1, 2)
                 for k in (.25, 1., 4.)]
        if profile == "normal":
            cases.extend([(0., 8, 1.), (0., 16, 1.)])
        for m, n, k in cases:
            rows = radial(k, n, m, profile)
            values.extend(rows)
            if m or k != 1.:
                continue
            for outer, inner, err in [(14., -15., 2e-9), (19., -22., 8e-13)]:
                ref = radial(k, n, m, profile, q_outer=outer, q_inner=inner, rtol=err)
                checks.append(dict(profile=profile, m=m, n=n, k=k, q_outer=outer,
                    q_inner=inner, rtol=err, max_log10_change=max(abs(x['log10_weight']-
                    y['log10_weight']) for x, y in zip(rows, ref)),
                    phase_change=abs(remainder(rows[0]['phase']-ref[0]['phase'], 2*pi))))
    write(folder, "modes_radial", values)
    write(folder, "modes_checks", checks)
    write(folder, "modes_time", (time_mode(k, ell, state)
          for state in ("in", "euclidean") for k in (.25, .5, 1., 2., 4.)
          for ell in (0, 1, 4, 12)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
