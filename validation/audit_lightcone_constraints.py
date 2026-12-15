"""Audit saved constraints and circle-gap bounds without importing the solver.

The finite residual integral is independently quadrature evaluated; the entire
remaining ultraviolet tail is checked from its explicit analytic formula.
"""
import argparse
import csv
from math import exp, expm1, hypot, isclose, sqrt
from pathlib import Path

from scipy.integrate import quad


def _read(folder, name):
    path = folder/name
    assert b'\r' not in path.read_bytes(), f'non-LF CSV: {name}'
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def _close(actual, expected):
    assert isclose(float(actual), float(expected), rel_tol=2e-11, abs_tol=2e-12), (actual, expected)


def _independent_mode_bound(mass, rate, n):
    omega = hypot(mass, n)
    r = rate*mass*mass/(2*omega**3)
    if n == 0:
        I = rate/(4*mass)
        variation = rate*rate/(2*mass*mass)
    else:
        u = mass/n
        def integrand(x):
            return x*abs(x*x-4)/(1+x*x)**2.5
        if u < 2:
            integral = quad(integrand, u, 2., epsabs=1e-12, epsrel=1e-12)[0]
            integral += quad(integrand, 2., float('inf'), epsabs=1e-12, epsrel=1e-12)[0]
        else:
            integral = quad(integrand, u, float('inf'), epsabs=1e-12, epsrel=1e-12)[0]
        I = rate*integral/(4*n)
        def F(x):
            return x*x*(x*x-4)/(4*(1+x*x)**3)
        values = [F(u)]
        values.extend(F(x) for x in (sqrt(5-sqrt(21)), sqrt(5+sqrt(21))) if x > u)
        values.append(0.)
        variation = (abs(values[0])+sum(abs(b-a) for a, b in zip(values, values[1:])))
        variation *= rate*rate/(n*n)
    amplitude = min(expm1(I)+r*exp(I)/2,
                    variation/4+(expm1(I)-I)/2+r*exp(I)/2)
    return omega*amplitude*amplitude


def audit(folder=None):
    folder = Path(folder) if folder is not None else Path(__file__).resolve().parents[1]/'results'
    constraints = _read(folder, 'lightcone_constraints.csv')
    assert len(constraints) == 27
    origins = {}
    for row in constraints:
        beta, a, time, mass = (float(row[key]) for key in
                               ('beta', 'a', 'worldsheet_tau', 'worldsheet_M'))
        _close(row['worldsheet_gamma'], beta*a)
        key = (beta, a)
        if time == 0:
            origins[key] = mass
        _close(mass, origins[key]*exp(beta*a*time))
        for key in ('virasoro_residual', 'mean_energy_residual',
                    'longitudinal_shape_error', 'longitudinal_velocity_error',
                    'level_matching_residual'):
            assert 0 <= float(row[key]) < 2e-9
        assert float(row['longitudinal_spatial_spread']) > 0
    assert len(origins) == 3

    circles = _read(folder, 'lightcone_bosonic_gap.csv')
    assert len(circles) == 12
    c, K = (1+2/sqrt(5))/6, 7*sqrt(21)/225
    for row in circles:
        mass, rate, N = float(row['worldsheet_M']), float(row['worldsheet_gamma']), int(row['cutoff'])
        assert N >= max(1., mass)
        finite = _independent_mode_bound(mass, rate, 0)+2*sum(
            _independent_mode_bound(mass, rate, n) for n in range(1, N+1))
        envelope = exp(c*rate/N)
        A, B = K/2+c*c*envelope/4, envelope/4
        tail = 2*sqrt(2)*A*A*rate**4/N**2+sqrt(2)*B*B*rate**2*mass**4/N**4
        _close(row['finite_D_bound'], finite)
        _close(row['tail_D_bound'], tail)
        _close(row['total_D_bound'], finite+tail)
        _close(row['orthogonal_gap_bound'], mass-2*(finite+tail))
        _close(row['relative_gap_bound'], 1-2*(finite+tail)/mass)
    return {'lightcone_constraints.csv': len(constraints),
            'lightcone_bosonic_gap.csv': len(circles)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder', type=Path)
    args = parser.parse_args()
    counts = audit(args.folder)
    print('lightcone independent audit PASS:', counts, 'total', sum(counts.values()))


if __name__ == '__main__':
    main()
