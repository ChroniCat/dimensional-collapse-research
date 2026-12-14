"""Rebuild all sixteen round-six tables and the regular-axis offline laboratory."""
import argparse
from pathlib import Path

from experiments import (axis_finite, axis_lab, axis_material, axis_quantum,
                         axis_stability)


def run(folder, jobs=4):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    axis_material.run(folder, jobs)
    axis_quantum.run(folder)
    axis_stability.run(folder)
    axis_finite.run(folder)
    axis_lab.run(folder)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    run(args.output, args.jobs)
