"""Audit contact-law records without importing the contact-law integrator."""
import argparse
import csv
from itertools import product
from math import isclose,isfinite,pi,sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.spatial.distance import pdist

from validation.audit import require


POWERS=(.25,.5,1.,1.01,1.02,2.,4.,8.,16.)
STEPS=(.0005,.00025,.000125)


def read(folder,name,header,count=None):
    with (folder/('axis_contact_'+name+'.csv')).open(encoding='utf8') as stream:
        reader=csv.DictReader(stream)
        require(reader.fieldnames==header.split(),name+' header')
        rows=[]
        for r in reader:
            require(None not in r and all(r.values()),name+' record width')
            v={k:x if k=='control' else float(x) for k,x in r.items()}
            require(all(isfinite(x) for k,x in v.items() if k!='control'),name+' finite data')
            rows.append(v)
    if count is not None:
        require(len(rows)==count,name+' row count')
    return rows


def index(rows,keys):
    result={tuple(r[k] for k in keys.split()):r for r in rows}
    require(len(result)==len(rows),'unique '+keys)
    return result


def close(a,b,message,rel=5e-10,tol=1e-11):
    require(isclose(a,b,rel_tol=rel,abs_tol=tol),f'{message}: {a} != {b}')


def topology(live,ii,jj):
    neighbours=[set() for _ in range(55)]
    for i,j in zip(ii[live],jj[live]):
        neighbours[i].add(j);neighbours[j].add(i)
    unseen=set(range(55));groups=[]
    while unseen:
        group=set();todo={min(unseen)}
        while todo:
            i=todo.pop();group.add(i);todo.update(neighbours[i]-group)
        groups.append(group);unseen-=group
    return len(groups),max(map(len,groups))


def audit(folder):
    folder=Path(folder)
    summary=read(folder,'summary','power step safety omega minimum at_minimum min_gap peak_repulsion '
        'max_speed max_radius peak_error peak_work rel_error steps subdivided min_step step_bound '
        'asymmetry connected_time control min_x min_y min_z broken_min components_min largest_min '
        'energy_floor focus_x focus_y focus_z broken_focus end_x end_y end_z broken_end components_end largest_end',28)
    specs=index(summary,'power step control')
    expected={(p,h,'main') for p,h in product(POWERS,STEPS)}|{(4.,.00025,'unloaded')}
    require(set(specs)==expected,'contact-law scan')
    residence=read(folder,'residence','power step control threshold zero one two three connected_zero '
        'connected_one connected_two connected_three first last',140)
    dwell=index(residence,'power step control threshold')
    require(set(dwell)=={key+(e,) for key in expected for e in (.01,.05,.1,.2,.5)},'threshold scan')
    for key,r in specs.items():
        close(r['safety'],80*r['step'],'scaled contact resolution')
        require(r['omega']==.5 and r['step_bound']<=r['safety']*(1+1e-7),'common stiffness and step bound')
        require(r['max_speed']<28 and r['max_radius']<38 and r['asymmetry']<1e-10,'local geometry bounds')
        require(0<r['min_step']<=r['step'] and r['min_gap']>0 and r['minimum']>0,'positive resolved distances')
        close(r['rel_error'],r['peak_error']/max(1.,r['peak_work']),'work balance normalization')
        for e in (.01,.05,.1,.2,.5):
            d=dwell[key+(e,)]
            total=[d[k] for k in ('zero','one','two','three')]
            conn=[d['connected_'+k] for k in ('zero','one','two','three')]
            require(min(total+conn)>=-1e-12 and all(x<=y+1e-11 for x,y in zip(conn,total)),
                    'duration positivity and connected subset')
            close(sum(total),pi,'full clock partition')
            close(sum(conn),r['connected_time'],'connected clock partition')
        require(0<r['energy_floor']<=r['minimum'],'energy floor below measured scale')
        if r['power']<=4:
            require(r['largest_min']==55 and r['components_min']==1,'minimum remains connected')
        if r['control']=='main' and r['power']<=4:
            require((r['broken_end'],r['components_end'],r['largest_end'])==(216,55,1),'final fractured state')
        elif r['control']=='unloaded':
            close(r['minimum'],1.,'unloaded equilibrium')
            require(r['broken_end']==0 and r['max_speed']<1e-12,'unloaded force control')
    for p in POWERS:
        triplet=[specs[p,h,'main'] for h in STEPS]
        for a,b in zip(triplet,triplet[1:]):
            require(b['rel_error']<.35*a['rel_error'],'work-error refinement')
            require(abs(a['minimum']-b['minimum'])<1e-6,'minimum refinement')
            require(abs(a['at_minimum']-b['at_minimum'])<.001,'minimum time grid refinement')
            require(a['broken_min']==b['broken_min'],'minimum graph refinement')
            for e in (.01,.05,.1,.2,.5):
                u,v=dwell[p,a['step'],'main',e],dwell[p,b['step'],'main',e]
                require(max(abs(u[k]-v[k]) for k in ('zero','one','two','three'))<2e-5,
                        'residence refinement')
        close(dwell[p,.00025,'main',.05]['connected_two'],dwell[p,.00025,'main',.05]['two'],
              'entire 5% thin interval remains connected')
    require(specs[1.01,.000125,'main']['minimum']<.05<specs[1.02,.000125,'main']['minimum'],
            'nearby contact laws cross the 5% criterion')

    lattice=np.array([q for q in product(range(-3,4),repeat=3)
                      if sum(q)%2==0 and sum(x*x for x in q)<=9],dtype=float)
    q0=lattice/sqrt(2)
    layers=np.digitize(np.linalg.norm(lattice,axis=1)/3,[.52,.78])
    ii,jj=np.triu_indices(55,1)
    original=abs(pdist(q0)-1)<1e-12
    k=.25*np.sqrt(np.array([1.5,1.,.7])[layers[ii]]*np.array([1.5,1.,.7])[layers[jj]])
    failure=np.minimum(np.array([.24,.19,.14])[layers[ii]],np.array([.24,.19,.14])[layers[jj]])
    links=read(folder,'links','power i j broken_at',1944)
    bonds=index(links,'power i j')
    require(set(bonds)=={(p,i,j) for p in POWERS for i,j in zip(ii[original],jj[original])},'original edge identities')
    history=read(folder,'history','power frame snapshot proper x y z smallest broken min_gap kinetic '
                 'elastic heat work error components largest',602)
    hist=index(history,'power frame')
    points=read(folder,'points','power frame node x y z vx vy vz',2530)
    nodes=index(points,'power frame node')
    require(set(nodes)=={key+(i,) for key,r in hist.items() if r['snapshot'] for i in range(55)},'complete snapshots')
    for p in POWERS:
        times=np.full(len(ii),-1.)
        for ix in np.flatnonzero(original):
            times[ix]=bonds[p,ii[ix],jj[ix]]['broken_at']
        require(np.all(((times[original]>0)&(times[original]<=pi))|(times[original]==-1)),'fracture times')
        first_split=None
        for t in sorted(set(times[original])-{-1.}):
            live=original & ((times>t+1e-11)|(times==-1))
            if topology(live,ii,jj)[0]>1:
                first_split=t;break
        close(first_split,specs[p,.00025,'main']['connected_time'],'connected time from fracture graph')
        frames=sorted((r for r in history if r['power']==p),key=lambda r:r['frame'])
        require([f['frame'] for f in frames]==list(range(len(frames))),'frame sequence')
        require(all(a['proper']<b['proper'] for a,b in zip(frames,frames[1:])),'increasing proper time')
        minimum=min(frames,key=lambda f:f['smallest'])
        require(minimum['snapshot']==1,'minimum point snapshot')
        close(minimum['smallest'],specs[p,.00025,'main']['minimum'],'saved minimum')
        radius=specs[p,.00025,'main']['energy_floor']/sqrt(7/32)
        inverted=(radius**(-p)+p*radius-(p+1))/(p*(p+1))
        close(21*.175*inverted,minimum['elastic'],'Jensen-bound energy inversion',rel=2e-9)
        for f in frames:
            close(f['smallest'],min(f[c] for c in 'xyz'),'diagonal covariance scale')
            if not f['snapshot']:
                continue
            q=np.array([[nodes[p,f['frame'],i][s] for s in ('x','y','z')] for i in range(55)])
            v=np.array([[nodes[p,f['frame'],i][s] for s in ('vx','vy','vz')] for i in range(55)])
            np.testing.assert_allclose(q.mean(axis=0),0,atol=2e-11)
            covariance=q.T@q/48
            np.testing.assert_allclose(covariance,np.diag(np.diag(covariance)),atol=2e-10)
            for name,size in zip('xyz',np.sqrt(np.diag(covariance))):
                close(f[name],size,'snapshot axis '+name)
            d=pdist(q)
            close(f['min_gap'],float(d.min()),'snapshot closest pair')
            live=original & ((f['proper']<times-1e-11)|(times==-1))
            require(topology(live,ii,jj)==(f['components'],f['largest']),'snapshot topology')
            require(f['broken']==int((original & ~live).sum()),'snapshot broken bonds')
            compressed=d<1.
            # Evaluate the defining potential independently in extended precision.
            dd=d[compressed].astype(np.longdouble)
            pp=np.longdouble(p)
            potential=float(np.sum(k[compressed]*(dd**(-pp)+pp*dd-(pp+1))/(pp*(pp+1))))
            tension=live & ~compressed
            potential+=float(np.sum(k[tension]*(failure[tension]/pi)**2*
                                   (1-np.cos(pi*(d[tension]-1)/failure[tension]))))
            heat=float(np.sum(2*k[original & ~live]*(failure[original & ~live]/pi)**2))
            kinetic=float(np.sum(v*v)/2)
            for key,value in (('elastic',potential),('kinetic',kinetic),('heat',heat)):
                close(f[key],value,'snapshot '+key,rel=2e-9,tol=3e-7)
            close(f['error'],kinetic+potential+heat-f['work'],'snapshot work',tol=4e-7)

    laws=read(folder,'laws','power distance potential repulsion curvature',90)
    require(set(index(laws,'power distance'))==set(product((0.,)+POWERS,(1.,.95,.9,.75,.5,.25,.1,.05,.02))),
            'contact law grid')
    for r in laws:
        p,d=r['power'],r['distance']
        potential=quad(lambda x:(x-d)*x**(-p-2),d,1,epsabs=1e-12,epsrel=1e-12)[0]
        force=quad(lambda x:x**(-p-2),d,1,epsabs=1e-12,epsrel=1e-12)[0]
        close(r['potential'],potential,'integrated contact energy')
        close(r['repulsion'],force,'integrated contact force')
        close(r['curvature'],d**(-p-2),'contact curvature')
    barrier=read(folder,'barrier','power stiffness energy barrier initial_relative_speed '
                 'terminal_relative_speed exact_time quadrature_time',3)
    require(set(index(barrier,'energy'))=={(E,) for E in (2.25,3.,5.)},'finite-barrier controls')
    for r in barrier:
        E=r['energy']
        require(r['power']==-.5 and r['stiffness']==1 and r['barrier']==2,'finite-barrier model')
        close(r['initial_relative_speed']**2/4,E,'initial relative kinetic energy')
        close(r['terminal_relative_speed']**2/4+2,E,'collision energy')
        time=quad(lambda x:x/sqrt(E-2*(1-x)**2),0,1,epsabs=1e-13,epsrel=1e-13)[0]
        close(r['exact_time'],time,'collision time',tol=1e-12)
        close(r['quadrature_time'],time,'recorded time quadrature',tol=1e-12)
    print('Contact audit passed for 28 evolutions, 46 full snapshots and 3 finite-barrier controls; 5337 rows')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,nargs='?',default=Path('results'))
    audit(parser.parse_args().folder)
