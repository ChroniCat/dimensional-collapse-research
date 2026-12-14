"""Regular-axis material evolution, free/control runs and step refinement."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import pi
from pathlib import Path

import numpy as np

from experiments.run import write
from solver.axis import beam
from solver.axis_material import run as evolve

MAIN = (0., .5, 2., 8.)
STEP = .00025


def cases():
    for w in MAIN:
        for h in (.0005,.00025,.000125):
            yield w,h,'main',{}
    yield 2.,STEP,'unloaded',dict(unloaded=True)
    yield 2.,STEP,'contact',dict(contact_only=True)
    for h in (.00025,.000125):
        yield .5,h,'rotate',dict(angle=22.5)
        yield .5,h,'warm',dict(kick=.01)


def single(case):
    w,h,control,flags=case
    net,frames,diag=evolve(w,h,**flags)
    focus=min(frames,key=lambda f:abs(f['proper']-pi/2))
    last=frames[-1]
    free_error=0.
    if not w:
        for r in frames:
            b=beam(r['proper'])
            free_error=max(free_error,float(np.max(abs(r['q']-net.q0*[b[k] for k in 'XYZ']))))
    stats={k:v for k,v in diag.items() if k not in ('below','events','breaks')}
    row=dict(omega=w,step=h,control=control,focus_x=focus['x'],focus_y=focus['y'],focus_z=focus['z'],
             broken_focus=focus['broken'],end_x=last['x'],end_y=last['y'],end_z=last['z'],
             broken=last['broken'],largest=last['largest'],components=last['components'],free_error=free_error,**stats)
    dwell=[]
    for e,below in diag['below'].items():
        d0,d1,d2=below[::-1]
        times=diag['events'][e]
        dwell.append(dict(omega=w,step=h,control=control,threshold=e,zero=d0,one=d1-d0,two=d2-d1,
                          three=pi-d2,first=times[0] if times else -1.,last=times[-1] if times else -1.))
    if control=='main' and h==STEP:
        return row,dwell,(net,frames,diag['breaks'])
    return row,dwell,None


def run(folder,jobs=2):
    folder.mkdir(parents=True,exist_ok=True)
    summary,residence,history,points,links,nodes=[],[],[],[],[],[]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for i,(row,dwell,raw) in enumerate(pool.map(single,cases()),1):
            summary.append(row)
            residence.extend(dwell)
            print('Axis material',i,flush=True)
            if raw is None:
                continue
            net,frames,breaks=raw
            w=row['omega']
            if not nodes:
                representatives = np.flatnonzero(np.all(net.q0 >= 0, axis=1))
                lookup = {tuple(net.q0[i]): int(i) for i in representatives}
                for i,q in enumerate(net.q0):
                    nodes.append(dict(node=i,representative=lookup[tuple(abs(q))],
                                      sx=int(np.sign(q[0])),sy=int(np.sign(q[1])),sz=int(np.sign(q[2])),
                                      x0=float(q[0]),y0=float(q[1]),z0=float(q[2]),layer=int(net.layers[i])))
            if w:
                for i,j,b in zip(net.i[net.bonds],net.j[net.bonds],breaks[net.bonds]):
                    links.append(dict(omega=w,i=int(i),j=int(j),broken_at=float(b) if np.isfinite(b) else -1.))
            for frame,f in enumerate(frames):
                history.append(dict(omega=w,frame=frame,**{k:v for k,v in f.items() if k not in ('q','v','live','groups')}))
                # Exact reflection orbits reduce storage while retaining all 55 nodes.
                for node in nodes:
                    i,j = node['node'],node['representative']
                    signs = np.array([node[k] for k in ('sx','sy','sz')])
                    if max(np.max(abs(f['q'][i]-signs*f['q'][j])),np.max(abs(f['v'][i]-signs*f['v'][j]))) > 1e-9:
                        raise ArithmeticError('Reflection compression is not valid')
                for k in representatives:
                    q,v=f['q'][k],f['v'][k]
                    points.append(dict(omega=w,frame=frame,node=int(k),x=float(q[0]),y=float(q[1]),z=float(q[2]),
                                       vx=float(v[0]),vy=float(v[1]),vz=float(v[2])))
    write(folder,'axis_material_summary',summary)
    write(folder,'axis_material_residence',residence)
    write(folder,'axis_material_history',history)
    write(folder,'axis_material_points',points)
    write(folder,'axis_material_links',links)
    write(folder,'axis_material_nodes',nodes)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=Path('results'))
    p.add_argument('--jobs',type=int,default=2)
    a=p.parse_args()
    run(a.output,a.jobs)
