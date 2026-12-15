"""Reproduce the specified target-field channel data (not physical string data)."""
import argparse
import csv
from math import pi
from pathlib import Path

from solver.null_waveguide import (out_gaussian, cauchy_amplitude, propagator_bound,
                                  dirac_lightfront_check)


def write_table(path,rows):
    with path.open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def generate(output='results'):
    output=Path(output)
    output.mkdir(parents=True,exist_ok=True)
    rows=[out_gaussian(x) for x in (.1,.08,.05,.03,.02,.01,.005,.002,.001,.0001,.00001)]
    write_table(output/'null_waveguide_out.csv',rows)
    rows=[cauchy_amplitude(epsilon,ratio) for epsilon in (.1,.05,.02,.01)
          for ratio in (1.1,1.5,2.,4.)]
    write_table(output/'null_waveguide_propagation.csv',rows)
    # At this ratio the un-subtracted zero-point phase is exactly pi.
    rows=[cauchy_amplitude(epsilon,1+2*pi*epsilon) for epsilon in (.1,.05,.02,.01,.005)]
    write_table(output/'null_waveguide_counterterm.csv',rows)
    rows=[propagator_bound(Omega,1.,2.,ratio)
          for Omega in (20.,40.,100.,240.,1000.,2400.) for ratio in (1.,2.,10.,1000.)]
    write_table(output/'null_waveguide_thresholds.csv',rows)
    rows=[dirac_lightfront_check(Omega,beta,p,k,y)
          for Omega,beta,p,k in ((10.,1.,1.,.7),(40.,.5,2.,1.3),(100.,2.,.4,.2))
          for y in (0.,.4,1.,2.)]
    write_table(output/'null_waveguide_dirac.csv',rows)
    return [output/name for name in ('null_waveguide_out.csv','null_waveguide_propagation.csv',
                                    'null_waveguide_counterterm.csv','null_waveguide_thresholds.csv',
                                    'null_waveguide_dirac.csv')]


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='results')
    args=parser.parse_args()
    for path in generate(args.output):
        print(path)
