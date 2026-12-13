"""Generate all M2 + M4 tables and the same-scale cloud figure in a fresh output folder."""

import argparse
from pathlib import Path

from experiments import atlas, m2, m2_controls, m4, melvin, pulse, pulse_cloud


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for experiment in (m4, melvin, pulse, pulse_cloud, m2_controls, m2):
        print(f"Computing {experiment.__name__}", flush=True)
        experiment.run(folder)
    atlas.plot(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reproduced"))
    run(parser.parse_args().output)
