"""Reproducible algebraic/oscillator evidence for the explicitly scoped quench."""
import argparse
import csv
from itertools import product
from math import exp, log
from pathlib import Path

import numpy as np
from solver.string_quench import Quench, oscillator_mode, winding_bound


def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def run(output):
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    q=Quench()
    history=[q.late_state(float(t),s) for s in (-10.,-5.,0.) for t in np.linspace(0,20,101)]
    write(output/'string_quench_history.csv',history)
    values=oscillator_mode(np.linspace(0,7,351))
    modes=[dict(worldsheet_time=t,coordinate=y,velocity=v,worldsheet_mass=m,energy=e,
                adiabatic_action=a,asymptotic_action=values['asymptotic_action'],
                adiabatic_parameter=ad)
           for t,y,v,m,e,a,ad in zip(values['time'],values['y'],values['velocity'],
                values['worldsheet_mass'],values['energy'],values['adiabatic_action'],values['adiabatic_parameter'])]
    write(output/'string_quench_oscillator.csv',modes)
    controls=[]
    for alpha in (.25,1.,4.):
        for beta in (.25,1.,4.):
            controls.append(dict(alpha_prime=alpha,beta=beta,**Quench(alpha,beta).central_charge()))
    write(output/'string_quench_central_charge.csv',controls)
    # This finite table checks the implementation. The all-winding result is
    # analytic: a nonzero integer vector has sum(w_i^2)>=1.
    winding=[dict(winding=','.join(map(str,w)),alpha_mass2_lower=winding_bound([4]*6,w))
             for w in product((-1,0,1),repeat=6) if any(w)]
    write(output/'string_quench_winding.csv',winding)
    gates=[dict(worldsheet_mass_threshold=m,space_min=-10.,space_max=0.,
                target_time_gate=q.uniform_worldsheet_gate(-10.,m),
                coupling_upper=exp(q.phi0),
                meaning='late-frame worldsheet mass; not a laboratory energy calibration')
           for m in (10.,100.,1000.,1e6)]
    write(output/'string_quench_gates.csv',gates)
    print('string quench: 5 tables,',sum(map(len,[history,modes,controls,winding,gates])),'rows')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',default='results');run(p.parse_args().output)
