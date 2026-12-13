"""Rebuild the ten round-five data tables and both offline experiments."""
import argparse
from pathlib import Path
from experiments import axis, orientation, orient_view, window


def run(folder, jobs=4):
    folder.mkdir(parents=True, exist_ok=True)
    axis.run(folder)
    window.run(folder)
    orientation.run(folder, jobs)
    orient_view.run(folder)
    # This page is itself the analytic solver in JavaScript. It needs no tables.
    page = Path(__file__).resolve().parents[1]/'results'/'axis.html'
    if (folder/'axis.html').resolve() != page:
        (folder/'axis.html').write_bytes(page.read_bytes())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    run(args.output, args.jobs)
