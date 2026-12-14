"""Finite Fermi clouds throughout a passage and their displaced thin event."""
import argparse
from math import pi
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar

from experiments.run import write
from solver.axis import beam
from solver.axis_finite import initial_points
from solver.axis_sync import synchronize,local_minimum_coefficients
from solver.material import sphere


def run(folder):
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    labels=sphere().q0
    coefficients=local_minimum_coefficients()
    history,summary,nodes=[],[],[]
    clock=np.unique(np.r_[np.linspace(0,pi,65),1.638973250701])
    for a in (.01,.001,.00001):
        starts=initial_points(labels,a)
        for t in clock:
            f=synchronize(labels,a,float(t),starts=starts)
            linear=beam(float(t))
            row=dict(spacing=a,proper=t,X=f['principal'][0],Y=f['principal'][1],Z=f['principal'][2],
                     linear_X=abs(linear['X']),linear_Y=abs(linear['Y']),linear_Z=abs(linear['Z']),
                     position_error=f['position_error'],event_residual=f['residual'],
                     norm_error=f['norm_error'],max_time_shift=max(abs(f['shifts'])))
            history.append(row)
            if t in (0.,pi/2,1.638973250701,pi):
                nodes.extend(dict(spacing=a,proper=t,node=i,
                                  x=q[0],y=q[1],z=q[2],shift=f['shifts'][i])
                             for i,q in enumerate(f['q']))
    for a in (.02,.01,.005,.001,.0001,.00001):
        starts=initial_points(labels,a)
        def evaluate(k):
            return synchronize(labels,a,pi/2+k*a*a,starts=starts)
        optimum=minimize_scalar(lambda k:evaluate(k)['principal'][2]/a**2,
                               bounds=(.5,1.4),method='bounded',options=dict(xatol=1e-5))
        if not optimum.success:
            raise ArithmeticError('No thin-event convergence')
        f=evaluate(float(optimum.x))
        focus=synchronize(labels,a,pi/2,starts=starts)
        summary.append(dict(spacing=a,shift=optimum.x,predicted_shift=coefficients['shift'],
                            proper=pi/2+optimum.x*a*a,
                            min_Z=f['principal'][2],Z_over_a2=f['principal'][2]/a**2,
                            predicted_Z=coefficients['thickness'],focus_Z=focus['principal'][2],
                            X=f['principal'][0],Y=f['principal'][1],residual=f['residual']))
    write(folder,'axis_sync_history',history)
    write(folder,'axis_sync_minimum',summary)
    write(folder,'axis_sync_points',nodes)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('results'))
    run(parser.parse_args().output)
