"""Exact static connection enclosures and bulk Noether surface diagnostics."""
import argparse
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
from math import exp,sqrt
from pathlib import Path

from experiments.run import write
from solver.axis_exceptional import slow_domain
from solver.axis_phase import geometry,slow_pair_charge
from validation.axis_phase_proof import certificate


def outward(value,upper=False):
    """A finite decimal which encloses the input Fraction on the chosen side."""
    with localcontext() as ctx:
        ctx.prec = 45
        ctx.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        return str(Decimal(value.numerator)/Decimal(value.denominator))


def run(folder):
    folder = Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    rows,connection = [],[]
    for degree in (48,64,80):
        result = certificate(degree)
        rows.append(dict(degree=degree,det_lower=outward(result['lower']),
                         det_upper=outward(result['upper'],True),
                         max_tail=outward(max(c['tail'] for c in result['columns']),True),
                         min_tail_margin=outward(min(c['tail_margin'] for c in result['columns']))))
        if degree == 64:
            for col,c in enumerate(result['columns']):
                for component,(lo,hi) in enumerate(c['bounds']):
                    connection.append(dict(degree=degree,column=col,component=component,
                                           lower=outward(lo),upper=outward(hi,True),
                                           tail=outward(c['tail'],True)))
    write(folder,'axis_phase_certificate',rows)
    write(folder,'axis_phase_connection',connection)
    rows = []
    for X in range(1,11):
        x,h,m,wp = geometry(X)
        f = exp(X)/(1+exp(2*X))**((2+sqrt(2))/2)
        fp = (1-(2+sqrt(2))*x)*f
        rows.append(dict(**slow_pair_charge(X),generator_over_h=f/h,
                         generator_prime_over_h=fp/h,
                         ordinary_form_density=slow_domain(X)['form_density']))
    write(folder,'axis_phase_charge',rows)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,default=Path('results'))
    run(cli.parse_args().output)
