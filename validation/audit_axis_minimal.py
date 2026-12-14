"""Audit five axis-minimal tables without importing either quantum solver."""
import argparse
from itertools import product
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from validation.audit import require
from validation.audit_round3 import close, index, read


def audit(folder):
    folder = Path(folder)
    # The repository writer serializes floats to 13 significant digits.
    xs = (0., float(format(1/6, '.13g')))
    coeffs = read(folder, 'axis_minimal_coefficients', 2,
                  'coupling a0 a1 a2 c0 c1A c1B c2A c2B')
    cs = index(coeffs, 'coupling', [(x,) for x in xs])
    expected = [(1., -1/3, -13/45, .5, 0., -1/6, -1/6, -.5),
                (1., 0., .1, .5, 1/6, 0., 1/12, -1/12)]
    for x, exact in zip(xs, expected):
        for key, value in zip('a0 a1 a2 c0 c1A c1B c2A c2B'.split(), exact):
            close(cs[x,][key], value, 'geometric '+key)

    thermal = read(folder, 'axis_minimal_heat', 14, 'coupling time K DA DB')
    index(thermal, 'coupling time', product(xs, (.002, .005, .01, .05, .2, 1., 5.)))
    for row in thermal:
        t, c = row['time'], cs[row['coupling'],]
        require(all(row[k] > 0 for k in ('K', 'DA', 'DB')), 'positive heat kernels')
        if t <= .01:
            for key, power, a, b, d in [('K', 2, 1., c['a1'], c['a2']),
                                      ('DA', 3, .5, c['c1A'], c['c2A']),
                                      ('DB', 3, .5, c['c1B'], c['c2B'])]:
                rem = row[key]*(16*pi*pi)*t**power-(a+b*t+d*t*t)
                require(abs(rem) < t**3, 'short-time geometric coefficient '+key)

    cuts = read(folder, 'axis_minimal_cutoff', 26,
                'coupling cutoff integrated_K integrated_DA integrated_DB subtracted_F subtracted_DA subtracted_DB')
    times = np.arange(2, 15)/1000
    ct = index(cuts, 'coupling cutoff', product(xs, times))
    for row in cuts:
        t, c = row['cutoff'], cs[row['coupling'],]
        for regulated, finite, power, simple, residue in [
            ('integrated_K', 'subtracted_F', 1/t, 0., c['a1']),
            ('integrated_DA', 'subtracted_DA', .25/t**2, c['c1A']/t, c['c2A']),
            ('integrated_DB', 'subtracted_DB', .25/t**2, c['c1B']/t, c['c2B'])]:
            counter = (power+simple-residue*(log(t)+np.euler_gamma))/(16*pi*pi)
            # Raw derivative integrals are O(t^-2); their 13-digit CSV
            # serialization, unlike the internal long double, loses ~1e-10.
            close(row[regulated]-counter, row[finite], 'local finite-part subtraction', tol=7e-10)

    controls = read(folder, 'axis_minimal_convergence', 12,
                    'coupling configuration lower upper count degree order tail wick DA DB fit_residual A B delta_A delta_B')
    cf = index(controls, 'coupling configuration', product(xs, range(6)))
    specs = [( .002, .014, 13, 4, 24, 64), (.0015, .0105, 13, 4, 28, 64),
             (.003, .021, 13, 4, 24, 64), (.002, .014, 13, 5, 24, 64),
             (.002, .014, 13, 4, 16, 64), (.002, .014, 13, 4, 24, 48)]
    for x in xs:
        base = cf[x, 0]
        for i, spec in enumerate(specs):
            row = cf[x, i]
            for key, value in zip('lower upper count degree order tail'.split(), spec):
                close(row[key], value, 'control metadata '+key)
            require(0 <= row['fit_residual'] < 1e-10, 'extrapolation fit residual')
            for key in ('wick', 'DA', 'DB', 'A', 'B'):
                close(row[key], base[key], 'control variation '+key, tol=2e-9)
            close(row['delta_A'], row['A']-base['A'], 'recorded A change')
            close(row['delta_B'], row['B']-base['B'], 'recorded B change')
        values = np.array([[ct[x, t][key] for key in ('subtracted_F', 'subtracted_DA', 'subtracted_DB')]
                           for t in times])
        fitted = np.polynomial.polynomial.polyfit(times/.014, values, 4)[0]
        for key, value in zip(('wick', 'DA', 'DB'), fitted):
            close(base[key], value, 'independent cutoff extrapolation '+key, tol=2e-11)

    rows = read(folder, 'axis_minimal_stress', 6,
                'coupling mu wick DA DB lap_wick local_zeta0 energy azimuthal radial circle trace gamma fall_energy fall_radial flux_magnitude')
    states = index(rows, 'coupling mu', product(xs, (.5, 1., 2.)))
    for x, mu in product(xs, (.5, 1., 2.)):
        row, c, base = states[x, mu], cs[x,], cf[x, 0]
        for key, residue in [('wick', 'a1'), ('DA', 'c2A'), ('DB', 'c2B')]:
            close(row[key], base[key]+2*log(mu)*c[residue]/(16*pi*pi), 'zeta scale '+key)
        F, DA, DB = row['wick'], row['DA'], row['DB']
        z0 = c['a2']/(16*pi*pi)
        lap = 4*(DA+DB-x*F)-2*z0
        A, B = DA+(x-.25)*lap-x*F, DB+(x/2-.25)*lap
        close(row['local_zeta0'], z0, 'local zeta at zero')
        close(row['lap_wick'], lap, 'spectral field equation')
        for key, value in [('energy', -A), ('azimuthal', A), ('radial', B), ('circle', B)]:
            close(row[key], value, 'metric-variation stress '+key)
        close(row['trace'], 2*(A+B), 'trace of tensor')
        close(row['trace'], (6*x-1)*lap/2+z0, 'local Ward identity')
        g2 = 1/.19
        close(row['gamma'], sqrt(g2), 'common infall at axis')
        close(row['fall_energy'], -A+(g2-1)*(B-A), 'boost energy')
        close(row['fall_radial'], B+(g2-1)*(B-A), 'boost pressure')
        close(row['flux_magnitude'], sqrt(g2*(g2-1))*abs(B-A), 'boost flux')
        close(row['fall_energy']*row['fall_radial']-row['flux_magnitude']**2, -A*B,
              'Lorentz invariant determinant')
        if x:
            # Independent round-six product determinant constants plus the
            # Weyl variation, evaluated at h=1, in the same zeta scheme.
            knownA = .000377166787141+1/(180*pi*pi)+log(mu)/(96*pi*pi)
            knownB = .000220909644081-1/(120*pi*pi)-log(mu)/(96*pi*pi)
            close(A, knownA, 'conformal control A', tol=2e-10)
            close(B, knownB, 'conformal control B', tol=2e-10)
    print('Axis minimal-scalar audit passed for 60 rows in five tables')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path('results'))
    audit(parser.parse_args().results)
