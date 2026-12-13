"""Reproduce the source, stability, material, and test-field experiments."""
import argparse
from pathlib import Path

from experiments import source, normal, falling_material, wall_modes, fracture, fracture_figure


def run(folder):
    for task in (source, normal, falling_material, wall_modes, fracture, fracture_figure):
        print(task.__name__, flush=True)
        task.run(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
