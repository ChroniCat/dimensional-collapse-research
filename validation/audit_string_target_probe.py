"""Independent target-space endpoint audit; no imports from solver/generator."""
import argparse
import csv
from itertools import product
from math import asinh, exp, expm1, fsum, gamma, hypot, log1p, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from validation.audit import require


def rows(folder, name, expected):
    with (Path(folder)/('string_target_'+name+'.csv')).open(newline='', encoding='utf8') as stream:
        result = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
    require(len(result)==expected, name+' row count')
    require(all(np.isfinite(list(row.values())).all() for row in result), name+' finite values')
    return result


def audit(folder):
    heat = rows(folder, 'heat', 30)
    states = rows(folder, 'states', 20)
    worldsheet = rows(folder, 'worldsheet', 36)
    heat_error = dimension_error = states_error = 0.
    for row in heat:
        a, d, sigma = row['a'], row['noncompact'], row['sigma']
        require(row['radius']==4 and d in (2,3) and sigma==16*a, 'endpoint scales')
        positive = fsum(exp(-a*n*n) for n in range(1,1000))
        second = fsum(n*n*exp(-a*n*n) for n in range(1,1000))
        log_theta = log1p(2*positive)
        reference = (4*pi*sigma)**(-d/2)*exp(6*log_theta)
        dimension = 24*a*second/(1+2*positive)
        err = abs(row['heat_per_large_volume']/reference-1)
        heat_error = max(heat_error, err)
        dimension_error = max(dimension_error, abs(row['dimension_excess']-dimension))
        require(err<2e-13, 'direct momentum lattice heat')
        require(abs(row['dimension_excess']-dimension)<3e-13, 'direct spectral dimension')
        require(abs(row['relative_kk_heat']-expm1(6*log_theta))<2e-13*(1+expm1(6*log_theta)),
                'positive KK correction')
        require(abs(row['heat_per_full_volume']*(8*pi)**6/reference-1)<3e-13, 'volume normalization')
        require(row['dimension_excess']>0 and row['relative_kk_heat']>0, 'strict finite-scale correction')
        require(row['dimension_excess']<=row['dimension_excess_bound']*(1+2e-13), 'dimension bound')
        require(row['relative_kk_heat']<=row['relative_heat_bound']*(1+2e-13), 'heat bound')
        if a>=20:
            require(row['dimension_excess']<1e-6 and row['relative_kk_heat']<2.5e-8,
                    'endpoint spectral tolerance')
    vectors = np.array(list(product(range(-2,3), repeat=6)))
    squares = np.sum(vectors*vectors, axis=1)
    for row in states:
        d, energy = row['noncompact'], row['energy']
        require(row['radius']==4 and row['kk_gap']==.25, 'target-space KK energy')
        factor = pi**(d/2)/gamma(d/2+1)/(2*pi)**d
        available = np.maximum(0, energy*energy-squares/16)
        reference = factor*float(np.sum(available**(d/2)))
        err = abs(row['cumulative_per_large_volume']/reference-1)
        states_error = max(states_error,err)
        require(err<3e-13,'explicit six-dimensional momentum count')
        if energy<.25:
            require(row['nonzero_kk_relative']==0, 'closed nonzero KK channels')
            require(abs(row['effective_count_dimension']-d)<1e-14, 'exact low-energy dimension')
    mode_error=0.
    for row in worldsheet:
        rate,M,n=row['worldsheet_gamma'],row['worldsheet_M_initial'],row['mode']
        end=row['worldsheet_interval']
        solution=solve_ivp(lambda t,y:[y[1],-(n*n+M*M*exp(2*rate*t))*y[0]],
                           (0,end),[0.,1.],method='DOP853',rtol=3e-13,atol=3e-15)
        require(solution.success,'independent mode Cauchy evolution')
        actual=float(solution.y[0,-1])
        require(abs(actual-row['retarded_ode'])<3e-10,'independent worldsheet retarded kernel')
        final=M*exp(rate*end)
        w0,w1=hypot(M,n),hypot(final,n)
        phase0=(w0-abs(n)*asinh(abs(n)/M))/rate
        phase1=(w1-abs(n)*asinh(abs(n)/final))/rate
        approximate=sin(phase1-phase0)/sqrt(w0*w1)
        bound=expm1(rate/(4*M)+rate/(4*final))/sqrt(w0*w1)
        require(abs(row['retarded_wkb']-approximate)<2e-12,'worldsheet WKB phase normalization')
        require(abs(row['error_bound']-bound)<3e-13,'Volterra error envelope')
        error=abs(actual-approximate)
        mode_error=max(mode_error,error/bound)
        require(error<bound,'single-worldsheet-mode retarded bound')
    summary=dict(tables=3,rows=86,max_heat_relative=heat_error,
                 max_dimension_absolute=dimension_error,max_count_relative=states_error,
                 max_worldsheet_error_bound_ratio=mode_error)
    print('Target-space endpoint audit passed:',summary)
    return summary


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,nargs='?',default=Path('results'))
    audit(parser.parse_args().folder)
