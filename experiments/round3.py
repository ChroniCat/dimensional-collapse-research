"""Recompute the three physical studies and their shared observer experiment."""
import argparse
from pathlib import Path

from experiments import warm, material, kk, bubble, thick, fall, observer


def run(folder):
    for experiment in (warm.run, material.generate, kk.run, bubble.run, thick.run, fall.run, observer.run):
        print(experiment.__module__, flush=True)
        experiment(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
