"""Independent local-probe audit; no imports from solver or generator.

Uses fixed Gauss-Legendre Fourier quadrature instead of adaptive quadrature,
and polynomial-weight Legendre position quadrature instead of Gauss-Jacobi.
The positive analytic interval, not a floating quadrature error estimate,
certifies the dimension distinction.
"""
import argparse
import csv
from math import exp, gamma, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import j0, jv, roots_legendre

from validation.audit import require


def read_rows(folder, name, expected):
    path = Path(folder)/('local_probe_'+name+'.csv')
    require(b'\r' not in path.read_bytes(), name+' LF bytes')
    with path.open(newline='', encoding='utf8') as stream:
        result = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    require(len(result) == expected, name+' row count')
    require(all(np.isfinite(list(row.values())).all() for row in result), name+' finite values')
    return result


def packet_integrals(d):
    area = 2*pi**(d/2)/gamma(d/2)
    integrals = [quad(lambda r: area*r**(d-1)*(1-r*r)**p, 0, 1,
                      epsabs=2e-13)[0] for p in (3, 6)]
    laplacian = quad(lambda r: area*r**(d-1)*(6*(1-r*r)*((d+4)*r*r-d))**2,
                     0, 1, epsabs=1e-12)[0]/integrals[1]
    return integrals[0]**2/integrals[1], laplacian


def fixed_fourier(d, delay, cutoff):
    nodes, weights = roots_legendre(2048)
    k = cutoff*(nodes+1)/2
    order = 3+d/2
    B2, _ = packet_integrals(d)
    spatial2 = B2*(gamma(order+1)*(2/k)**order*jv(order, k))**2
    temporal2 = (gamma(4.5)*(4/k)**3.5*jv(3.5, k/2))**2
    angular = j0(4*k) if d == 2 else np.sinc(4*k/pi)
    measure = k/(2*pi) if d == 2 else k*k/(2*pi*pi)
    return -cutoff/2*float(np.dot(weights, measure*spatial2*temporal2*angular*np.cos(k*delay)))


def legendre_position(delay, order=12, angular=24):
    nodes, weights = roots_legendre(order)
    s = (nodes+1)/2
    radial_weights = weights/2*(1-s)**3*4
    radius = np.sqrt(s)
    angle = 2*pi*np.arange(angular)/angular
    x = np.outer(radius, np.cos(angle)).reshape(-1)
    y = np.outer(radius, np.sin(angle)).reshape(-1)
    spatial_weights = np.repeat(radial_weights/angular, angular)
    distance2 = (4+x[:, None]-x[None, :])**2+(y[:, None]-y[None, :])**2
    pair = spatial_weights[:, None]*spatial_weights[None, :]
    time_weights = weights*(1-nodes*nodes)**3/(32/35)
    value = 0.
    for i, u in enumerate(nodes):
        for j, v in enumerate(nodes):
            time = delay+(v-u)/2
            value += time_weights[i]*time_weights[j]*float(np.sum(
                pair*time/(2*pi*(time*time-distance2)**1.5)))
    return 7*pi/16*value


def audit(folder):
    signals = read_rows(folder, 'signals', 10)
    fourier = read_rows(folder, 'fourier', 10)
    positions = read_rows(folder, 'position', 4)
    budgets = read_rows(folder, 'budgets', 18)
    diamonds = read_rows(folder, 'diamonds', 5)
    temporal_l1 = quad(lambda u: abs(72*u-120*u**3), -1, 1,
                       points=[-sqrt(3/5), 0., sqrt(3/5)], epsabs=1e-12)[0]/(32/35)
    require(abs(temporal_l1-273/8) < 5e-13, 'third temporal derivative constant')
    max_fourier = max_position = max_zero = 0.
    for row in signals:
        d, T = int(row['noncompact']), row['delay']
        require(d in (2, 3) and row['radius'] == 1 and row['pulse_halfwidth'] == .5
                and row['separation'] == 4 and row['cutoff'] == 64, 'fixed source protocol')
        require(row['timelike_margin'] == T-7 and row['timelike_margin'] > 0,
                'all source/detector pairs strictly timelike')
        lower = 7/32*(T+1)/((T+1)**2-4)**1.5
        upper = 7/32*(T-1)/((T-1)**2-36)**1.5
        require(abs(row['final_lower']-lower) < 1e-15, 'analytic late lower bound')
        require(abs(row['final_upper']-upper) < 1e-12, 'analytic late upper bound')
        reference = fixed_fourier(d, T, 64.)
        max_fourier = max(max_fourier, abs(reference-row['response']))
        require(abs(reference-row['response']) < 8e-13, 'independent fixed Fourier quadrature')
        if d == 2:
            position = legendre_position(T)
            error = abs(position-row['position_response'])
            max_position = max(max_position, error)
            require(error < 2e-11, 'independent positive position integral')
            require(lower < position < upper, 'strict positive analytic interval')
            require(abs(position-reference) < row['truncation_bound']+2e-11,
                    'position/Fourier agreement')
        else:
            max_zero = max(max_zero, abs(row['response']))
            require(row['position_response'] == row['initial_exact'] == 0., 'cone support zero')
            require(abs(reference) < row['truncation_bound']+8e-13, '3D Fourier zero control')
    for row in fourier:
        d, K = int(row['noncompact']), row['cutoff']
        _, laplacian = packet_integrals(d)
        bound = (temporal_l1/.5**3)**2*laplacian/K**10
        require(abs(row['truncation_bound']/bound-1) < 2e-14, 'Sobolev-Parseval tail bound')
        reference = fixed_fourier(d, 8., K)
        require(abs(row['response']-reference) < 8e-13, 'cutoff quadrature control')
    reference = legendre_position(8.)
    for row in positions:
        require(row['radial_order'] == row['temporal_order'] and
                row['angular_order'] == 2*row['radial_order'], 'position integration grid')
        require(abs(row['response']-reference) < 4e-11, 'positive quadrature convergence')
        require(abs(row['absolute_difference']-abs(row['response']-row['fourier_reference']))
                < 1e-20, 'reported cross-representation difference')
    strict = 0
    lower = 63/(32*77**1.5)
    for row in budgets:
        ea, eb, v = row['leakage_source'], row['leakage_detector'], row['local_potential_bound']
        coefficient = sqrt(1-ea*ea)*sqrt(1-eb*eb)
        initial = ea*eb+9*v
        final = coefficient*lower-ea*eb-9*v
        require(abs(row['zero_coefficient']-coefficient) < 1e-15, 'zero-mode overlap coefficient')
        require(abs(row['kk_error']-ea*eb) < 1e-15, 'KK block unitarity bound')
        require(abs(row['potential_error']-9*v) < 1e-15, 'Duhamel potential bound')
        require(abs(row['initial_absolute_upper']-initial) < 1e-15, 'initial robust upper bound')
        require(abs(row['final_lower']-final) < 1e-15, 'final robust lower bound')
        require(abs(row['separation_gap']-(final-initial)) < 1e-15, 'robust detection gap')
        strict += int(final > initial)
    for row in diamonds:
        extent = row['radius']+row['delay']/2+row['pulse_halfwidth']
        require(row['diamond_s_upper'] == row['center_s']+extent, 'diamond upper S')
        require(row['diamond_s_lower'] == row['center_s']-extent, 'diamond lower S')
        phi = row['dilaton_intercept']+row['diamond_s_upper']*row['length_unit_over_ls']/2
        require(row['phi_max'] == phi == -25., 'late stationary dilaton envelope')
        require(abs(row['coupling_max']/exp(phi)-1) < 1e-15, 'weak coupling diamond')
    require(len({row['absolute_start'] for row in diamonds}) == 5, 'five translated experiments')
    summary = dict(tables=5, rows=47, tests_of_robust_separation=strict,
                   max_independent_fourier_absolute=max_fourier,
                   max_independent_position_absolute=max_position,
                   max_initial_fourier_absolute=max_zero)
    print('Local endpoint probe audit passed:', summary)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, nargs='?', default=Path('results'))
    audit(parser.parse_args().folder)
