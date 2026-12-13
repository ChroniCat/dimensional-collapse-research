"""Cross-audit finite-resolution and relative-pressure data without the solver."""
import argparse
import csv
from itertools import product
from math import exp, expm1, isfinite, isclose, log, pi, sqrt
from pathlib import Path

from validation.audit import require


def read(folder, name, columns, key, grid):
    out = {}
    with (folder/("window_"+name+".csv")).open(encoding="utf8") as f:
        rows = csv.DictReader(f)
        require(rows.fieldnames == columns.split(), name+" schema")
        for row in rows:
            require(None not in row and all(row.values()), name+" width")
            data = {}
            for k, value in row.items():
                if k in ("case", "where"):
                    data[k] = value
                else:
                    data[k] = float(value)
                    require(isfinite(data[k]), "nonfinite "+k)
            ident = tuple(data[k] for k in key.split())
            require(ident not in out, name+" duplicate")
            out[ident] = data
    require(set(out) == set(grid), name+" grid")
    return out


def close(x, y, message):
    require(isclose(x, y, rel_tol=2e-10), message)


def audit(folder):
    folder = Path(folder)
    ks = (.125, .5, 1., 2., 4.)
    values = read(folder, 'equator', 'k ell euclidean out gap', 'k ell',
                  product(ks, (0, 1, 2, 3, 8, 16, 64, 128, 1024)))
    for (k, l), row in values.items():
        eu = row['euclidean']
        require(2*eu*sqrt(l*l+.25+k*k) >= 1-1e-10 and
                0 < eu <= 3 and 2*l*eu <= 1+1e-10, 'equator frequency comparison')
        close(row['out'], eu+row['gap'], 'amplitude gap')
        close(row['gap']*expm1(2*pi*k), 2*eu, 'thermal factor')
        if l < 3:
            # The adjacent-l product cancels the intermediate Gamma function.
            close(4*eu*values[k, l+1]['euclidean']*((l+.5)**2+k*k), 1., "recursion")
    exps = (0, 1, 2, 3, 4, 6, 8, 10, 12, 14)
    grid = [(k, float(format(2.**(-j), '.13g'))) for k, j in product(ks, exps)]
    windows = read(folder, 'smear', 'k sigma modes euclidean out_minus_e remainder tail',
                   'k sigma', grid)
    for k in ks:
        previous = 0
        for j in exps:
            sigma = 2.**(-j)
            r = windows[k, float(format(sigma, '.13g'))]
            s = r['euclidean']
            require(r['modes'] == 6/sigma and 0 < r['tail'] < 4e-18, 'window cutoff')
            require(previous < s < 5-log(sigma), 'window envelope')
            previous = s
            close(s+log(sigma), r['remainder'], 'angular remainder')
            close(r['out_minus_e']*expm1(2*pi*k), 2*s, 'window factor')
        require(abs(previous-windows[k, 2.**-12]['euclidean']-log(4)) < 2e-5,
                'logarithmic coefficient')

    cases = [('normal', site, outer, 100.00000025)
             for site, outer in product(('wall', 'tip'), (.125, .0625, .03125))]
    cases += [(case, 'tip', .125, 10**j)
              for case, j in product(('family', 'critical'), (4, 5, 6, 8, 10, 12))]
    table = read(folder, 'pressure', 'case where outer x_tip c D F_tip r circumference '
                 'classical theta_floor azi_floor pressure_floor relative_floor',
                 'case where outer x_tip', cases)
    for (case, site, outer, x), row in table.items():
        r, c, D = row['r'], row['c'], row['D']
        close(c, {'normal': .9, 'family': .5, 'critical': sqrt(.5)}[case], 'slope')
        close(row['circumference'], 2*pi*outer*r, 'circumference')
        f = .6*x*(1-x**-4)**2
        close(row['F_tip'], 1+f, 'profile')
        classical = row['classical']
        t, a = row['theta_floor'], row['azi_floor']
        if site == 'tip':
            close(r, 1/D, 'radius')
            close(classical, r**2*(2+2*f-3*c*sqrt((.5+3.5*x**-4)*f)), 'classical tip')
            require(.30 < t < pi*pi/30 and a == 0, 'monopole floor')
            if case == 'critical':
                close(log(D), sqrt(2)*log(table['family', 'tip', outer, x]['D']), 'family pair')
        else:
            require(r == .05 and .27 < t < pi*pi/30 and .08 < a < pi*pi/90, 'wall floor')
            close(classical, .1749027441923438, 'classical at 5%')
        close(row['pressure_floor'], (t+a)/row['circumference']**4, 'pressure dimension')
        close(row['relative_floor']*classical, 8*pi*row['pressure_floor'], 'coupling')
    print("Window audit passed for", len(values), "amplitudes,", len(windows),
          "windows and", len(table), "pressure bounds")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path, default=Path("results"), nargs="?")
    audit(cli.parse_args().folder)
