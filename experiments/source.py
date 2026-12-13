"""Rebuild the canonical scalar uplift, direct four-dimensional checks and trials."""
import argparse
from pathlib import Path

import numpy as np

from experiments.run import write
from solver.source import check_4d, cone, trial, wall


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    grid = np.r_[np.geomspace(1e-6, .1, 101)[:-1], np.linspace(.1, 1., 101)]
    write(folder, 'source_wall', (wall(z) for z in grid))
    write(folder, 'source_cone', cone())
    write(folder, 'source_checks', (check_4d(z, h) for h in (.004, .002, .001, .0005)
          for z in (.0001, .0002, .0004, .0006, .00072, .001, .1, .4, .7, .9, .99)))
    write(folder, 'source_trial', (trial(c) for c in (.90, .95, .96, .97, .98, .99)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
