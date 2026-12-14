"""Rebuild the seventh-round tables and standalone comparison page."""
import argparse
from pathlib import Path

from experiments import axis_contact, axis_minimal, axis_sync, axis_round7


def run(folder, jobs=3):
    from experiments import axis_exceptional
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    axis_contact.run(folder, jobs)
    axis_minimal.run(folder)
    axis_sync.run(folder)
    axis_exceptional.run(folder)
    axis_round7.run(folder)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    parser.add_argument('--jobs', type=int, default=3)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    run(args.output, args.jobs)
