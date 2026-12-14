"""Reproduce matched-contact-law sensitivity on the regular-axis background."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import pi
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from experiments.run import write
from solver.axis_contact import run as evolve,compression,finite_barrier_collision,rms_energy_floor


POWERS = (.25,.5,1.,1.01,1.02,2.,4.,8.,16.)
STEPS = (.0005,.00025,.000125)
STEP = .00025


def cases():
    for p in POWERS:
        for h in STEPS:
            yield p,h,'main',{}
    yield 4.,STEP,'unloaded',dict(unloaded=True)


def single(case):
    power,step,control,flags=case
    net,frames,diag=evolve(power,step=step,**flags)
    minimum=min(frames,key=lambda f:f['smallest'])
    focus=min(frames,key=lambda f:abs(f['proper']-pi/2))
    last=frames[-1]
    row={k:v for k,v in diag.items() if k not in ('below','connected_below','events','breaks')}
    row.update(control=control,min_x=minimum['x'],min_y=minimum['y'],min_z=minimum['z'],
               broken_min=minimum['broken'],components_min=minimum['components'],largest_min=minimum['largest'],
               energy_floor=float(rms_energy_floor(minimum['elastic'],power)),
               focus_x=focus['x'],focus_y=focus['y'],focus_z=focus['z'],broken_focus=focus['broken'],
               end_x=last['x'],end_y=last['y'],end_z=last['z'],broken_end=last['broken'],
               components_end=last['components'],largest_end=last['largest'])
    dwell=[]
    for e,b in diag['below'].items():
        c=diag['connected_below'][e]
        event=diag['events'][e]
        dwell.append(dict(power=power,step=step,control=control,threshold=e,
                          zero=float(b[2]),one=float(b[1]-b[2]),two=float(b[0]-b[1]),three=float(pi-b[0]),
                          connected_zero=float(c[2]),connected_one=float(c[1]-c[2]),
                          connected_two=float(c[0]-c[1]),connected_three=float(diag['connected_time']-c[0]),
                          first=event[0] if event else -1.,last=event[-1] if event else -1.))
    if control=='main' and step==STEP:
        return row,dwell,(net,frames,diag['breaks'])
    return row,dwell,None


def run(folder,jobs=3):
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    summary,residence,history,points,links=[],[],[],[],[]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for i,(row,dwell,raw) in enumerate(pool.map(single,cases()),1):
            summary.append(row)
            residence.extend(dwell)
            print('Axis contact',i,flush=True)
            if raw is None:
                continue
            power=row['power']
            net,frames,breaks=raw
            selection={0,len(frames)-1,min(range(len(frames)),key=lambda k:abs(frames[k]['proper']-pi/2)),
                       min(range(len(frames)),key=lambda k:frames[k]['smallest'])}
            # Preserve each saved frame directly adjacent to a 5% crossing.
            for k in range(1,len(frames)):
                if (frames[k-1]['smallest']<=.05)!=(frames[k]['smallest']<=.05):
                    selection.update((k-1,k))
            for frame,f in enumerate(frames):
                history.append(dict(power=power,frame=frame,snapshot=int(frame in selection),
                    **{k:v for k,v in f.items() if k not in ('q','v','live','groups')}))
                if frame not in selection:
                    continue
                for node,(q,v) in enumerate(zip(f['q'],f['v'])):
                    points.append(dict(power=power,frame=frame,node=node,
                                       x=float(q[0]),y=float(q[1]),z=float(q[2]),
                                       vx=float(v[0]),vy=float(v[1]),vz=float(v[2])))
            for i,j,b in zip(net.i[net.bonds],net.j[net.bonds],breaks[net.bonds]):
                links.append(dict(power=power,i=int(i),j=int(j),broken_at=float(b) if np.isfinite(b) else -1.))
    write(folder,'axis_contact_summary',summary)
    write(folder,'axis_contact_residence',residence)
    write(folder,'axis_contact_history',history)
    write(folder,'axis_contact_points',points)
    write(folder,'axis_contact_links',links)
    laws=[]
    for p in (0.,)+POWERS:
        for d in (1.,.95,.9,.75,.5,.25,.1,.05,.02):
            U,derivative,curvature=compression(d,p)
            laws.append(dict(power=p,distance=d,potential=float(U),repulsion=float(-derivative),
                             curvature=float(curvature)))
    write(folder,'axis_contact_laws',laws)
    barrier=[]
    for energy in (2.25,3.,5.):
        time=quad(lambda x:x/np.sqrt(energy-2*(1-x)**2),0,1,
                  epsabs=1e-13,epsrel=1e-13)[0]
        barrier.append(dict(power=-.5,stiffness=1.,energy=energy,barrier=2.,
                            initial_relative_speed=float(2*np.sqrt(energy)),
                            terminal_relative_speed=float(2*np.sqrt(energy-2)),
                            exact_time=finite_barrier_collision(energy),quadrature_time=float(time)))
    write(folder,'axis_contact_barrier',barrier)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('results'))
    parser.add_argument('--jobs',type=int,default=3)
    args=parser.parse_args()
    if args.jobs<1:
        parser.error('--jobs must be positive')
    run(args.output,args.jobs)
