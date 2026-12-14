"""Reconstruct all nodes, energies and bond graphs from the compressed material tables."""
import argparse
import csv
from itertools import product
from math import cos,pi,sqrt,isfinite,isclose
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist

from validation.audit import require


def read(folder,name,keys,count=None):
    with (folder/('axis_material_'+name+'.csv')).open(encoding='utf8') as f:
        rows=csv.DictReader(f)
        require(rows.fieldnames==keys.split(),name+' header')
        data=[]
        for r in rows:
            require(None not in r and all(r.values()),name+' width')
            v={k:x if k=='control' else float(x) for k,x in r.items()}
            require(all(isfinite(x) for k,x in v.items() if k!='control'),name+' finite')
            data.append(v)
    if count is not None:
        require(len(data)==count,name+' count')
    return data


def close(a,b,message,rel=5e-10,atol=2e-10):
    require(isclose(a,b,rel_tol=rel,abs_tol=atol),message+f' {a} != {b}')


def unique(rows,keys):
    out={tuple(r[k] for k in keys.split()):r for r in rows}
    require(len(out)==len(rows),'duplicate '+keys)
    return out


def audit(folder):
    folder=Path(folder)
    specs=read(folder,'summary','omega step control focus_x focus_y focus_z broken_focus end_x end_y end_z '
               'broken largest components free_error minimum at_minimum min_x min_y min_z min_gap max_speed '
               'max_radius peak_repulsion step_bound peak_error peak_work rel_error asymmetry steps',18)
    scans=unique(specs,'omega step control')
    expected={(w,h,'main') for w,h in product((0.,.5,2.,8.),(.0005,.00025,.000125))}
    expected.update({(2.,.00025,c) for c in ('unloaded','contact')})
    expected.update({(.5,h,c) for h,c in product((.00025,.000125),('rotate','warm'))})
    require(set(scans)==expected,'scan grid')
    dwell=read(folder,'residence','omega step control threshold zero one two three first last',90)
    residence=unique(dwell,'omega step control threshold')
    require(set(residence)=={key+(e,) for key in expected for e in (.01,.05,.1,.2,.5)},'threshold grid')
    for key,row in scans.items():
        require(row['steps']>6000 and row['minimum']>=0 and row['minimum']<=1,'scan bounds')
        require(row['max_speed']<28 and row['max_radius']<39,'local extent and speed')
        require(row['step_bound']<.4 and 0<=row['rel_error']<1e-5,'resolved force scales')
        for e in (.01,.05,.1,.2,.5):
            r=residence[key+(e,)]
            lengths=[r[k] for k in ('zero','one','two','three')]
            require(min(lengths)>=-1e-12,'negative duration')
            close(sum(lengths),pi,'clock partition')
            if r['first']!=-1:
                require(0<r['first']<=r['last']<pi,'threshold crossing times')
        if row['control']=='main' and row['omega']:
            require(row['asymmetry']<1e-10 and row['min_gap']>.019,'mirror control')
    for w in (0.,.5,2.,8.):
        seq=[scans[w,h,'main'] for h in (.0005,.00025,.000125)]
        for r,s in zip(seq,seq[1:]):
            for k in ('broken','components','largest','broken_focus'):
                require(r[k]==s[k],'topology refinement '+k)
            require(s['rel_error']<.4*r['rel_error'],'work refinement')
            require(abs(r['minimum']-s['minimum'])<3e-6,'minimum refinement')
            require(abs(r['at_minimum']-s['at_minimum'])<.001,'time refinement')
            for e in (.01,.05,.1,.2,.5):
                l=residence[w,r['step'],'main',e]
                t=residence[w,s['step'],'main',e]
                require(max(abs(l[k]-t[k]) for k in ('zero','one','two','three'))<2e-5,'duration refinement')

    nodes=read(folder,'nodes','node representative sx sy sz x0 y0 z0 layer',55)
    nodes=unique(nodes,'node')
    lattice=[v for v in product(range(-3,4),repeat=3) if sum(v)%2==0 and sum(x*x for x in v)<=9]
    q0=np.asarray(lattice)/sqrt(2.)
    layers=np.digitize(np.linalg.norm(lattice,axis=1)/3,[.52,.78])
    for i,q in enumerate(q0):
        n=nodes[i,]
        np.testing.assert_allclose([n[k] for k in ('x0','y0','z0')],q,atol=1e-12)
        require(n['layer']==layers[i],'material layer')
        j=int(n['representative'])
        require(np.all(q0[j]>=0) and np.allclose(abs(q),q0[j]),'reflection representative')
        require(tuple(n[k] for k in ('sx','sy','sz'))==tuple(np.sign(q)),'reflection signs')
    representatives={int(n['representative']) for n in nodes.values()}
    require(len(representatives)==13,'reflection orbit count')
    ii,jj=np.triu_indices(55,1)
    d0=pdist(q0)
    bonds=abs(d0-1)<1e-12
    pairs=set(zip(ii[bonds],jj[bonds]))
    links=read(folder,'links','omega i j broken_at',648)
    links=unique(links,'omega i j')
    require(set(links)=={(w,i,j) for w in (.5,2.,8.) for i,j in pairs},'bond grid')
    hist=read(folder,'history','omega frame proper x y z smallest order_x order_z broken min_gap '
              'kinetic elastic heat work error components largest',523)
    history=unique(hist,'omega frame')
    points=read(folder,'points','omega frame node x y z vx vy vz',6799)
    points=unique(points,'omega frame node')
    require(set(points)=={key+(i,) for key in history for i in representatives},'point grid')
    norm=(q0[:,0]**2).sum()
    strength=np.array([1.5,1.,.7])[layers]
    failure=np.minimum(np.array([.24,.19,.14])[layers[ii]],np.array([.24,.19,.14])[layers[jj]])
    for w in (0.,.5,2.,8.):
        frames=sorted((r for (omega,_),r in history.items() if omega==w),key=lambda r:r['frame'])
        require([r['frame'] for r in frames]==list(range(len(frames))),'frame sequence')
        require(all(a['proper']<b['proper'] for a,b in zip(frames,frames[1:])),'clock order')
        close(frames[0]['proper'],0.,'initial time')
        close(frames[-1]['proper'],pi,'final time')
        minimum=1.
        for frame in frames:
            t=frame['proper']
            q=np.zeros_like(q0);v=q.copy()
            for i in range(55):
                n=nodes[i,];r=points[w,frame['frame'],n['representative']]
                signs=np.array([n[k] for k in ('sx','sy','sz')])
                q[i]=signs*[r[k] for k in ('x','y','z')]
                v[i]=signs*[r[k] for k in ('vx','vy','vz')]
            d=pdist(q)
            cov=q.T@q/norm
            sizes=np.sqrt(np.maximum(np.linalg.eigvalsh(cov),0))
            minimum=min(minimum,sizes[0])
            for k,x in zip(('x','y','z'),np.sqrt(np.diag(cov))):
                close(frame[k],x,'axis '+k)
            close(frame['smallest'],sizes[0],'smallest scale')
            close(frame['order_x'],np.sum(q[:,0]*q0[:,0])/norm,'radial order')
            close(frame['order_z'],np.sum(q[:,2]*q0[:,2])/norm,'compact order')
            close(frame['min_gap'],d.min(),'contact gap')
            live=np.zeros(len(ii),dtype=bool)
            if w:
                for index,(i,j) in enumerate(zip(ii,jj)):
                    if bonds[index]:
                        b=links[w,i,j]['broken_at']
                        live[index]=(b==-1 or t<b-1e-11)
            k=w*w*np.sqrt(strength[ii]*strength[jj])
            compress=d<1
            elastic=np.sum(k[compress]*(d[compress]-1)**2/(2*d[compress])) if w else 0.
            tension=live & ~compress
            elastic+=np.sum(k[tension]*(failure[tension]/pi)**2*(1-np.cos(pi*(d[tension]-1)/failure[tension])))
            heat=np.sum(2*k[bonds & ~live]*(failure[bonds & ~live]/pi)**2) if w else 0.
            kinetic=float(np.sum(v*v)/2)
            for name,value in [('kinetic',kinetic),('elastic',elastic),('heat',heat)]:
                close(frame[name],value,'energy '+name,atol=1e-8)
            close(frame['error'],kinetic+elastic+heat-frame['work'],'work balance',atol=2e-8)
            require(frame['broken']==(int((bonds & ~live).sum()) if w else 0),'broken count')
            adjacency=[set() for _ in range(55)]
            for i,j in zip(ii[live],jj[live]):
                adjacency[i].add(j);adjacency[j].add(i)
            unseen=set(range(55));groups=[]
            while unseen:
                group=set();todo={min(unseen)}
                while todo:
                    i=todo.pop();group.add(i);todo.update(adjacency[i]-group)
                groups.append(group);unseen-=group
            require((frame['components'],frame['largest'])==(len(groups),max(map(len,groups))),'graph shape')
        close(minimum,scans[w,.00025,'main']['minimum'],'saved minimum')
    print('Axis material audit passed, 18 evolutions and 523 reconstructed frames')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path,default=Path('results'),nargs='?')
    audit(cli.parse_args().folder)
