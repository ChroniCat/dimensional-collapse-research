"""Witnesses for the angular window and compact-minus-cover pressure bounds."""
import argparse
from pathlib import Path

from experiments.run import write
from solver.window import pressure, surface, window_sum, equator


def comparisons():
    for k in (.125, .5, 1., 2., 4.):
        for ell in (0, 1, 2, 3, 8, 16, 64, 128, 1024):
            e, out, gap = equator(k, ell)
            yield dict(k=k, ell=ell, euclidean=e, out=out, gap=gap)


def witnesses():
    for outer in (.125, .0625, .03125):
        yield surface(outer)
        yield pressure("normal", (1+1e8)**.25, outer)
    for case in ("family", "critical"):
        for exponent in (4, 5, 6, 8, 10, 12):
            yield pressure(case, (1+10**(4*exponent))**.25, .125)


def run(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, "window_equator", comparisons())
    write(folder, "window_smear", (window_sum(k, 2.**(-j))
          for k in (.125, .5, 1., 2., 4.) for j in (0, 1, 2, 3, 4, 6, 8, 10, 12, 14)))
    write(folder, "window_pressure", witnesses())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output', type=Path, default=Path('results'))
    run(cli.parse_args().output)
