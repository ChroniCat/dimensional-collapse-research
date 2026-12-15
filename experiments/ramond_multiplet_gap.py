"""Reproduce the auxiliary full-heavy-multiplet circle gap bounds."""
import argparse
import csv
from pathlib import Path

from solver.ramond_multiplet_gap import multiplet_bound


def run(output=None):
    output = Path(output) if output is not None else Path(__file__).resolve().parents[1]/'results'
    output.mkdir(parents=True, exist_ok=True)
    rows = [multiplet_bound(rate*ratio, rate)
            for rate in (.3, 1., 2., 5.) for ratio in (10., 30., 100.)]
    name = 'ramond_multiplet_gap.csv'
    with (output/name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(f'{name}: {len(rows)} rows')
    return {name: len(rows)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    run(parser.parse_args().output)


if __name__ == '__main__':
    main()
