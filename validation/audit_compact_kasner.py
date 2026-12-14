"""Audit saved geometric-collapse tables without importing their generator.

Curvature is reconstructed from the original metric jets. Heat observables use
an independent direct Fourier sum, including where the solver uses Poisson
resummation. Analytic theorems, not finite tables, establish future persistence.
"""
import argparse
import csv
from fractions import Fraction as F
from math import exp, isfinite, log, pi, sqrt
from pathlib import Path

import numpy as np

from validation.test_compact_kasner import metric_curvature


def read(folder, name, count):
    with (Path(folder)/('compact_kasner_'+name+'.csv')).open(encoding='utf8') as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    assert len(rows) == count, (name, len(rows), count)
    assert all(isfinite(value) for row in rows for value in row.values()), name
    return rows


def close(actual, expected, tolerance=8e-12, scale=None):
    reference = max(1., abs(expected)) if scale is None else scale
    error = abs(actual-expected)/reference
    assert error <= tolerance, (actual, expected, error)
    return error


def audit(folder):
    history = read(folder, 'history', 183)
    thresholds = read(folder, 'thresholds', 18)
    region = read(folder, 'nec', 24)
    probe = read(folder, 'probe', 9)
    powers = (F(1, 3), F(1, 5), F(1, 10))
    curvature_error = heat_error = 0.
    integers = np.arange(-1000, 1001)
    for case, q in enumerate(powers):
        p = (1+q)/2
        rows = [r for r in history if r['case'] == case]
        assert len(rows) == 61
        for frame, row in enumerate(rows):
            assert row['frame'] == frame
            t = row['time']
            close(log(t), frame/60*2/float(q)*log(10))
            close(row['p'], float(p))
            close(row['q'], float(q))
            close(row['a'], t**float(p))
            close(row['b'], t**(-float(q)))
            a, b = row['a'], row['b']
            close(row['volume'], a*a*b)
            close(row['volume'], t)
            close(row['H_plane']*t, float(p))
            close(row['H_circle']*t, -float(q))
            ricci, K, _ = metric_curvature(t, p, q)
            for index, key in ((0, 'ricci00'), (1, 'ricci_plane'), (3, 'ricci_circle')):
                curvature_error = max(curvature_error, close(row[key]*t*t, ricci[index]*t*t))
            curvature_error = max(curvature_error, close(row['kretschmann']*t**4, K*t**4))
            scalar = -ricci[0]+sum(ricci[1:])
            close(row['scalar_curvature']*t*t, scalar*t*t)
            sources = (ricci[0]+scalar/2, ricci[1]-scalar/2, ricci[3]-scalar/2)
            for key, value in zip(('source_density', 'source_plane', 'source_circle'), sources):
                close(row[key]*t*t, value*t*t)
            close(row['nec_plane']*t*t, (sources[0]+sources[1])*t*t)
            close(row['nec_circle']*t*t, (sources[0]+sources[2])*t*t)
            amplitude2 = float((1+q)*(1-3*q)/2)
            close(row['scalar_amplitude']**2, amplitude2)
            close(row['source_density']*t*t, amplitude2/2)
            close(row['gh_bound'], pi*b/2)
            close(row['kk_gap']*b, 1)
            close(row['adiabatic_parameter']*t/b, float(max(p, q)))
            sigma, radius = row['diffusion_time'], row['ball_radius']
            close(sigma, .01)
            close(radius, .1)
            u = sigma/b**2
            close(row['u'], u)
            weights = np.exp(-u*integers**2)
            theta = weights.sum()
            heat = theta/(8*pi*pi*b*sigma)
            ds = 2+2*u*np.dot(integers**2, weights)/theta
            heat_error = max(heat_error, close(row['heat_density']/heat, 1),
                             close(row['spectral_dimension'], ds))
            assert 2-1e-14 <= row['spectral_dimension'] <= 3+1e-14
            assert 0 <= row['relative_series_tail'] <= 1e-15
            assert 0 <= row['dimension_series_tail'] <= 1e-15
            assert 0 <= row['series_terms'] <= 10
            assert row['poisson'] == int(u < pi)
            close(row['log_nonzero_heat_norm'], -u)
            close(row['nonzero_heat_norm'], exp(-u))
            reach = min(radius, pi*b)
            volume = 2*pi*(radius*radius*reach-reach**3/3)
            dimension = 3 if radius <= pi*b else 4*pi*pi*b*radius*radius/volume
            close(row['ball_volume']/volume, 1)
            close(row['volume_dimension'], dimension)
        assert all(r1['b'] > r2['b'] for r1, r2 in zip(rows, rows[1:]))
        assert all(r1['u'] < r2['u'] for r1, r2 in zip(rows, rows[1:]))
        close(rows[-1]['u'], 100.)
    expected_grid = {(case, sigma, leakage) for case in range(3)
                     for sigma in (.0001, .01, 1.) for leakage in (.01, .000001)}
    assert {(int(r['case']), r['diffusion_time'], r['leakage']) for r in thresholds} == expected_grid
    for row in thresholds:
        q = powers[int(row['case'])]
        sigma, leakage = row['diffusion_time'], row['leakage']
        close(row['q'], float(q))
        close(row['p'], float((1+q)/2))
        time = max(1., (log(1/leakage)/sigma)**(1/(2*float(q))))
        close(row['time_heat_threshold']/time, 1.)
        close(row['radius_at_heat_threshold'], time**(-float(q)))
        close(row['time_spectral_001']/max(1., (9/sigma)**(1/(2*float(q)))), 1.)
        close(row['ball_radius'], sqrt(sigma))
        close(row['volume_excess'], leakage)
        target_b = sqrt(sigma)/pi*sqrt(3*leakage/(2+leakage))
        close(row['time_volume_threshold']/max(1., target_b**(-1/float(q))), 1.)
    for k, row in enumerate(region, 1):
        q = F(k, 60)
        close(row['q'], float(q))
        close(row['p_lower'], float(q*(q+1)/(1-q)))
        close(row['p_upper'], float(1-q))
        close(row['wec_p_lower'], float(2*q))
        assert row['feasible'] == int(3*q <= 1)
    for row in probe:
        power = (F(4, 3), F(1, 3), F(1))[int(row['kind'])]
        close(row['ratio_power'], float(power))
        close(row['initial_relative_load']*row['estimated_backreaction_time']**float(power), 1.)
        close(row['radius_at_estimate'], row['estimated_backreaction_time']**(-1/3))
        close(row['gap_at_estimate']*row['radius_at_estimate'], 1.)
        assert row['fixed_background_probe'] == 1
    result = dict(tables=4, rows=234, max_scaled_curvature_error=curvature_error,
                  max_heat_error=heat_error, persisted_claim='analytic thresholds, not table extrapolation')
    print('Compact Kasner independent audit:', result, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path('results'))
    audit(parser.parse_args().results)
