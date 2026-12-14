"""Reproduce full radial minimal-field stress and independent numerical controls."""
import argparse
import csv
from math import atanh, pi, tanh
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from solver.axis_radial import (CONFIGURATIONS, asymptotic, coefficients,
                                conservation, falling_stress, finite_parts,
                                samples, stress)
from solver.axis_minimal import stress as old_axis
from solver.axis_quantum import stress as old_conformal

RADII = tuple(np.arange(31)/100*3)+(.925, .95, .975, .99, .995)
CONTROL_RHOS = (0., .7, 1.5, 2.5)


def _write(folder, name, rows):
    # Keep raw-cutoff inputs at binary64 round-trip precision. The finite
    # subtracted quantities are saved separately before their cancellation.
    rows = list(rows)
    with (folder/('axis_radial_'+name+'.csv')).open('w', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def run(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    couplings = (0., 1/6)
    _write(folder, 'stress', (stress(float(r), z) for z in couplings for r in RADII))
    _write(folder, 'fall', (falling_stress(i*pi/60, coupling=z)
                          for z in couplings for i in range(61)))

    controls, cuts, coeffs, comparisons = [], [], [], []
    for z in couplings:
        for rho in CONTROL_RHOS+(3.,):
            c = coefficients(rho, z)
            coef = {key: c[key] for key in ('rho', 'r', 'h', 'coupling', 'R', 'a1',
                                           'a1p', 'a1pp', 'a2', 'Qbar', 'a1bar',
                                           'a2bar', 'c0', 'c0p', 'c0pp', 'c2rad', 'c2A')}
            for i, axis in enumerate('ABC'):
                coef['Ric'+axis] = c['Ric'][i]
                coef['M'+axis] = c['M'][i]
                coef['heat_c2A' if axis == 'A' else 'c2'+axis] = c['c2'][i]
                coef['c2bar'+axis] = c['c2bar'][i]
            coeffs.append(coef)
            base = stress(tanh(rho), z)
            # Direct l sums are deliberately limited to the two small-radius
            # controls; all other runs use the independently checked expansion.
            configs = range(6) if rho in (0., .7) else range(5) if rho < 3 else range(3)
            for configuration in configs:
                part = finite_parts(rho, z, configuration).copy()
                row = stress(tanh(rho), z, configuration=configuration)
                part.update(A=row['azimuthal'], B=row['radial'], C=row['circle'],
                            delta_A=row['azimuthal']-base['azimuthal'],
                            delta_B=row['radial']-base['radial'],
                            delta_C=row['circle']-base['circle'])
                controls.append(part)
            times, values, raw, count = samples(rho, z)
            for t, value, regulated in zip(times, values, raw):
                row = dict(rho=rho, coupling=z, cutoff=float(t))
                for key, val, reg in zip(('Fbar', 'Fbar_prime', 'Fbar_second', 'DAbar', 'DBbar'),
                                         value, regulated):
                    row['subtracted_'+key] = val
                    row['integrated_'+key] = reg
                cuts.append(row)
        if z == 0:
            reference = old_axis(0.)
            measured = stress(0.)
            comparisons.append(dict(coupling=z, r=0., mu=1.,
                                    A=measured['azimuthal'], B=measured['radial'], C=measured['circle'],
                                    reference_A=reference['azimuthal'],
                                    reference_B=reference['radial'], reference_C=reference['circle']))
        else:
            for r in (0., .3, .6, .9, .98, .995):
                for mu in (.5, 1., 2.):
                    reference, measured = old_conformal(r, mu), stress(r, z, mu)
                    comparisons.append(dict(coupling=z, r=r, mu=mu,
                                            A=measured['azimuthal'], B=measured['radial'], C=measured['circle'],
                                            reference_A=reference['azimuthal'],
                                            reference_B=reference['radial'], reference_C=reference['circle']))
    _write(folder, 'coefficients', coeffs)
    _write(folder, 'convergence', controls)
    _write(folder, 'cutoff', cuts)
    _write(folder, 'comparison', comparisons)
    wards = [conservation(rho, z, step=step)
             for z in couplings for rho in (.3, .7, 1.2, 1.8) for step in (.01, .02)]
    wards.extend(conservation(.7, 0., mu=mu, step=.01) for mu in (.5, 2.))
    _write(folder, 'conservation', wards)
    exterior = []
    for z in couplings:
        for mu in (.5, 1., 2.):
            for terms in (2, 4, 8, 12):
                row = asymptotic(z, mu, terms)
                del row['rho']  # endpoint at infinity, not a finite numerical point
                row['winding_terms'] = terms
                exterior.append(row)
    _write(folder, 'asymptotic', exterior)

    events = []
    for configuration in (0, 1, 2):
        rho = brentq(lambda rho: stress(tanh(rho), configuration=configuration)['energy'],
                     1., 1.5, xtol=2e-8)
        row = stress(tanh(rho), configuration=configuration)
        events.append(dict(configuration=configuration, coupling=0., mu=1.,
                           rho=rho, r=row['r'], residual_energy=row['energy']))
    _write(folder, 'zero', events)
    return {path.stem: sum(1 for _ in path.open())-1
            for path in sorted(folder.glob('axis_radial_*.csv'))}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    print(run(parser.parse_args().output))
