"""Recheck the fifth-round data, including agreement between the three routes."""

import argparse
import csv
from itertools import product
import json
from math import (asinh, atan2, comb, cos, cosh, exp, hypot, log, pi, sin,
                  sinh, sqrt)
from pathlib import Path

from scipy.integrate import quad

from experiments.orient_view import pack
from validation import audit_orientation, audit_window
from validation.audit import require
from validation.audit_round3 import close, index, read


def check_orbit(row, ri, v, phase):
    j = ri*v/sqrt(1-v*v)
    om = hypot(1, j)
    ci = 1/sqrt(1-ri**2)
    ui = ri*ci
    p, q = row['xi'], row['eta']
    u = hypot(p, q)
    lo = v/om/ci/sqrt(1-v*v)
    angle = j*phase/om
    close(row['proper'], phase/om, 'proper time')
    close(row['tau'], atan2(hypot(1, lo)*sin(phase), ci*cos(phase)), 'unwrapped time')
    close(row['j'], j, 'angular momentum')
    close(row['omega'], om, 'frequency')
    close(row['rmin'], abs(v)/ci, 'turning radius')
    close(p*cos(angle)+q*sin(angle), ui*cos(phase), 'co-rotating first component')
    close(q*cos(angle)-p*sin(angle), lo*sin(phase), 'co-rotating second component')
    close(row['rho'], asinh(u), 'proper distance')
    close(row['r'], u/hypot(1, u), 'radius')


def axis(folder):
    fields = 'proper tau j omega xi eta rho r rmin'
    orbit = read(folder, 'axis_orbit', 378, 'ri speed '+fields)
    for group, (ri, v) in enumerate(product((.5, .9, .99), (0., .001, .01, .1, .25, .5))):
        prev = -1
        for i, r in enumerate(orbit[group*21:(group+1)*21]):
            require((r['ri'], r['speed']) == (ri, v) and r['tau'] > prev, 'ordered orbit')
            check_orbit(r, ri, v, pi*(i/20))
            prev = r['tau']
            if i == 10:
                close(r['r'], r['rmin'], 'closest approach')
    rows = read(folder, 'axis_beam', 121, fields+' X Y Z VX VY VZ Kx Ky Kz')
    for i, r in enumerate(rows):
        t, ci = pi*(i/120), 1/sqrt(.19)
        check_orbit(r, .9, 0., t)
        c = cosh(r['rho'])
        k = (ci/c**2)**2
        expected = (cos(t), c*cosh(r['tau'])/ci, ci*cos(t)/c,
                    sin(t), c*sinh(r['tau']), (sin(t)+t*(ci**2-1)*cos(t))/(ci*c),
                    -1., 2*k-1, 2/c**2-3*k)
        for name, val in zip('X Y Z VX VY VZ Kx Ky Kz'.split(), expected):
            close(r[name], val, 'beam '+name)
    focus = rows[60]
    require(focus['X'] == focus['Z'] == 0 < focus['Y'] and
            focus['VX']*focus['VZ'] > 0, 'focus and independent velocity response')

    modes = read(folder, 'axis_modes', 40, 'j n mass eigen axis tiny half')
    tab = index(modes, 'j n mass', product(range(5), range(4), range(2)))
    for (j, n, m), r in tab.items():
        j, n = int(j), int(n)
        beta = sqrt(1+j*j+m*m)
        close(sqrt(r['eigen']), 1+j+beta+2*n, 'mode frequency')
        for name, x in [('axis', 0.), ('tiny', .001), ('half', .5)]:
            # Terminating hypergeometric series, independent of eval_jacobi.
            total = term = comb(n+j, n)
            for l in range(n):
                term *= (l-n)*(n+j+beta+1+l)*x*x/((1+j+l)*(1+l))
                total += term
            close(r[name], x**j*(1-x*x)**((1+beta)/2)*total, 'mode '+name)


def critical(folder):
    rows = read(folder, 'critical_fall', 27, 'L D core_A core_K start_r z2 r gamma '
                'static_K ric_uu scaled_ric')
    grid = index(rows, 'L z2', product((10**n for n in range(4, 13)), (.01, .25, .81)))
    with (folder/'window_pressure.csv').open(encoding='utf8') as stream:
        pressure = {float(r['x_tip']): r for r in csv.DictReader(stream) if r['case']=='critical'}

    for (L, X), r in grid.items():
        # Direct log(x) quadrature only on the interior part of the geodesic.
        def radius(x):
            def integrand(t):
                a = exp(t)
                y = (L**4-a**4)/(L**4-1)
                return sqrt(.15*(1+7*a**-4)*a/(1+.6*y*a*(1-a**-4)**2))
            return exp(-quad(integrand, 0, log(x), epsabs=1e-12, epsrel=1e-12)[0])

        D = r['D']
        x = (1+X*(L**4-1))**.25
        close(r['start_r'], radius(2), 'release radius')
        close(r['r'], radius(x), 'interior radius')
        close(D, grid[L, .25]['D'], 'shared core')
        if L in pressure:
            close(D, float(pressure[L]['D']), 'classical and quantum geometry')
        gamma = sqrt((L**4-16)*X/(15*(1-X)))*r['r']/r['start_r']
        close(r['gamma'], gamma, 'boost')
        for a, y, radius_here, label in ((L, 0., 1/D, 'core_K'), (x, 1-X, r['r'], 'static_K')):
            v = a**-4
            n, f = .5+3.5*v, .6*a*(1-v)**2
            g = 1-n*y/4+7*v*(1-v)*y/(4*n)+(1-y)/2
            S = sqrt(n*f*(1+y*f)/2)
            V = n*y*f/8
            P, Q = 1+f-4*V+(.5-g)*S, -1-f+S-V
            M, N = S/2-V, (g-1)*S+2*V
            close(r[label], 4*radius_here**4*(2*P*P+Q*Q+2*M*M+N*N), label)
            # Ricci contractions in the static frame, then a radial boost.
            tt, radial = P-Q+M, -2*P-N
            if not y:
                close(r['core_A'], -tt/D**2, 'core curvature')
                if L in pressure:
                    # The pressure comparison uses R_circle - R_azimuth.
                    close((-N-2*M+tt)/D**2, float(pressure[L]['classical']),
                          'classical Ricci anisotropy')
            else:
                close(r['ric_uu'], radius_here**2*(tt+(tt+radial)*(gamma**2-1)), 'tidal trace')
        close(r['scaled_ric'], r['ric_uu']/D**6, 'sixth power scaling')


def audit(folder):
    folder = Path(folder)
    audit_orientation.audit(folder)
    audit_window.audit(folder)
    axis(folder)
    critical(folder)
    page = (folder/'orientation.html').read_text(encoding='utf8')
    embedded = json.loads(page.split('const d=', 1)[1].split(';', 1)[0])
    require(embedded == pack(folder), 'viewer graphs differ from the CSV data')
    source = Path(__file__).resolve().parents[1]/'results'/'axis.html'
    require((folder/'axis.html').read_bytes() == source.read_bytes(), 'analytic page copy')
    print('Round 5 passed for ten CSV tables (6043 rows), embedded graphs and analytic page copy')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder', type=Path, default=Path('results'), nargs='?')
    audit(cli.parse_args().folder)
