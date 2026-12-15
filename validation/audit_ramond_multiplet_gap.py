"""Saved-table audit of the added Majorana and multiplet energy bounds."""
import argparse
import csv
from math import floor, hypot, isclose, sqrt
from pathlib import Path


def audit(folder=None):
    folder = Path(folder) if folder is not None else Path(__file__).resolve().parents[1]/'results'
    path = folder/'ramond_multiplet_gap.csv'
    assert b'\r' not in path.read_bytes()
    with path.open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 12
    def close(actual, expected):
        assert isclose(float(actual), float(expected), rel_tol=2e-12, abs_tol=2e-12), (actual, expected)
    for row in rows:
        mass, gamma = float(row['worldsheet_M']), float(row['worldsheet_gamma'])
        N = floor(mass)
        assert mass >= max(1., 10*gamma)
        assert N == int(row['fermion_cutoff'])
        finite = 0.
        for n in range(1, N+1):
            omega = hypot(mass, n)
            amplitude = gamma*n*mass/(2*omega**3)
            amplitude /= 1-gamma*n*n/(24*omega**3)
            finite += 2*omega*amplitude*amplitude
        tail = sqrt(2)*(gamma*mass/4+gamma*gamma/8)**2/N**2
        close(row['fermion_zero_excess'], 0.)
        close(row['fermion_finite_D_bound'], finite)
        close(row['fermion_tail_D_bound'], tail)
        close(row['fermion_total_D_bound'], finite+tail)
        close(row['fermion_uniform_D_bound'], gamma*gamma)
        assert finite+tail < gamma*gamma
        total = float(row['boson_D_bound'])+finite+tail
        close(row['multiplet_D_bound'], total)
        close(row['multiplet_gap_bound'], mass-2*total)
        close(row['relative_gap_bound'], 1-2*total/mass)
        close(row['uniform_half_gap_threshold'], max(1., 10*gamma, 82*gamma*gamma/5))
    return {'ramond_multiplet_gap.csv': len(rows)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder', type=Path)
    counts = audit(parser.parse_args().folder)
    print('Ramond multiplet audit PASS:', counts)


if __name__ == '__main__':
    main()
