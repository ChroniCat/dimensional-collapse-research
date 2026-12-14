"""Audit exact interval tables and Noether charges without their generator."""
import argparse
import csv
from fractions import Fraction
from math import exp,sqrt
from pathlib import Path
import numpy as np

from validation.audit import require
from validation.audit_round3 import read,index,close
from validation.axis_phase_proof import certificate
from validation.audit_axis_exceptional import form_density
from validation.test_axis_exceptional import cauchy
from validation.test_axis_phase import charge_from_jets


def exact_rows(folder,name):
    with (folder/(name+'.csv')).open(encoding='utf-8',newline='') as fp:
        return [{k:Fraction(v) for k,v in row.items()} for row in csv.DictReader(fp)]


def slow_lie(X,j=-1):
    """Independently differentiate the residual Lie vector, without the solver."""
    x,h = 1/(1+np.exp(-2*X)),1/(1+np.exp(2*X))
    m,b = x*h,2+sqrt(2)
    f = np.exp(X)/(1+np.exp(2*X))**(b/2)
    y = 1-b*x
    fp,fpp = y*f,(y*y-2*b*m)*f
    T = -fp/m
    Tp = (-fpp+2*(1-2*x)*fp)/m
    S = -j*f/m
    Sp = -j*(fp-2*(1-2*x)*f)/m
    return np.array([Tp+h*T,h*T-j*S,(j*T+Sp)/2,x*T-f,
                     np.sqrt(m/2)*T,S])


def audit(folder):
    folder = Path(folder)
    rows = exact_rows(folder,'axis_phase_certificate')
    require(len(rows)==3 and [r['degree'] for r in rows]==[48,64,80],
            'certificate degree coverage')
    results = {}
    for row in rows:
        r = results[int(row['degree'])] = certificate(int(row['degree']))
        require(row['det_lower']<=r['lower']<=r['upper']<=row['det_upper'],
                'outward determinant enclosure')
        require(Fraction(-22254,1000)<row['det_lower']<row['det_upper']<Fraction(-22253,1000),
                'strict nonzero normalized determinant')
        tail = max(c['tail'] for c in r['columns'])
        margin = min(c['tail_margin'] for c in r['columns'])
        require(tail<=row['max_tail'] and 0<row['min_tail_margin']<=margin,
                'exact all-orders geometric tail bound')
        require(row['max_tail']-tail < Fraction(1,10**40) and
                margin-row['min_tail_margin'] < Fraction(1,10**40),
                'tight outward certificate summaries')
    require(all(b['max_tail']<a['max_tail'] for a,b in zip(rows,rows[1:])),
            'certificate degree refinement')
    conn = exact_rows(folder,'axis_phase_connection')
    require(len(conn)==25,'five-dimensional connection matrix')
    require([(r['degree'],r['column'],r['component']) for r in conn]==
            [(64,c,k) for c in range(5) for k in range(5)],'connection index coverage')
    for row in conn:
        col = results[64]['columns'][int(row['column'])]
        lo,hi = col['bounds'][int(row['component'])]
        require(row['lower']<=lo<=hi<=row['upper'] and row['tail']>=col['tail'],
                'component enclosure including all omitted coefficients')
    charge = read(folder,'axis_phase_charge',10,
                  'X charge scaled asymptote generator_over_h generator_prime_over_h ordinary_form_density')
    index(charge,'X',[(x,) for x in range(1,11)])
    nu = sqrt(2)
    for row in charge:
        X = row['X']
        h,x = 1/(1+exp(2*X)),1/(1+exp(-2*X))
        f = exp(X)/(1+exp(2*X))**((2+nu)/2)
        fp = (1-(2+nu)*x)*f
        a,ap,_ = cauchy(slow_lie,X)
        direct = charge_from_jets(X,a,ap,f,fp,1,-1)
        close(direct.real,-.68*row['charge'],'direct metric-jet Noether surface form',
              tol=2e-10,rel=2e-9)
        require(abs(direct.imag)<2e-10,'real conjugate charge coefficient')
        close(row['scaled'],row['charge']*exp((2*nu-2)*X),'charge decay scaling')
        close(row['asymptote'],-4*(1+nu),'asymptotic surface coefficient')
        close(row['generator_over_h'],f/h,'generator surface factor')
        close(row['generator_prime_over_h'],fp/h,'generator derivative surface factor')
        close(row['ordinary_form_density'],form_density(X),'auxiliary ordinary density',rel=3e-8)
    require(abs(charge[-1]['scaled']+4*(1+nu))<1e-6,'surface-charge coefficient limit')
    require(all(abs(b['charge'])<abs(a['charge']) and
                b['ordinary_form_density']>a['ordinary_form_density']
                for a,b in zip(charge,charge[1:])),
            'surface charge decays while auxiliary form density grows')
    print('Axis phase audit passed: 3 exact certificates, 25 connection entries, '
          '10 independently reconstructed Noether surface records')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path,default=Path('results'),nargs='?')
    audit(cli.parse_args().folder)
