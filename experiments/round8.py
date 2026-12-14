"""Reproduce the four round-eight data sets and their standalone page."""
import argparse
from pathlib import Path

from experiments import axis_constitutive, axis_optics, axis_phase, axis_radial, axis_round8


def run(folder, jobs=3):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    axis_constitutive.run(folder, jobs)
    axis_optics.run(folder)
    axis_phase.run(folder)
    axis_radial.run(folder)
    axis_round8.run(folder)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    parser.add_argument('--jobs', type=int, default=3,
                        help='workers for the fixed-mass material lattice controls')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    run(args.output, args.jobs)
