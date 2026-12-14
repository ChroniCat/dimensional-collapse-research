"""Joint sixth-round audit, including finite Fermi events and the offline page.

The finite-cloud checks push the recorded Fermi vectors forward through the
spacelike exponential and compare the resulting events with the timelike
worldlines. They do not call the finite-cloud generator or its root solver.
"""
import argparse
import csv
from itertools import product
import json
from math import asinh, cos, cosh, pi, sin, sinh, sqrt
from pathlib import Path

import numpy as np

from validation import audit_axis_material, audit_axis_quantum, audit_axis_stability
from validation.audit import require
from validation.audit_round3 import read, index, close


def table(folder, name):
    with (folder/('axis_'+name+'.csv')).open(encoding='utf8') as stream:
        return list(csv.DictReader(stream))


def finite(folder):
    summary=read(folder,'axis_finite',8,'spacing X Y Z X_over_a Z_over_a2 predicted_X '
                 'predicted_Y predicted_Z max_time_offset orthogonality')
    sizes=(.04,.02,.01,.005,.001,.0001,.00001,.000001)
    scan=index(summary,'spacing',[(a,) for a in sizes])
    nodes=read(folder,'axis_finite_nodes',110,'spacing node label_x label_y label_z '
               'p0 q0 phi0 x y z time_offset')
    grid=index(nodes,'spacing node',product((.01,.00001),range(55)))
    labels=np.array([q for q in product(range(-3,4),repeat=3)
                     if sum(q)%2==0 and sum(x*x for x in q)<=9],dtype=float)/sqrt(2)
    ci,ui,T=1/sqrt(.19),.9/sqrt(.19),pi/2
    S=48/55
    pref=sinh(T)*cosh(T)/2
    coefficients=(.9*pref/ci*sqrt((1986/3025)/S),
                  cosh(T)/ci,pref*sqrt((107/110)/S))
    previous=float('inf')
    for a in sizes:
        r=scan[a,]
        require(min(r['X'],r['Y'],r['Z'])>0 and r['max_time_offset']>0,
                'finite positive scales')
        require(0<=r['orthogonality']<1e-12*a*a,'finite residual record')
        close(r['X_over_a'],r['X']/a,'radial scaling')
        close(r['Z_over_a2'],r['Z']/a**2,'compact scaling',tol=1e-11)
        for name,c in zip(('predicted_X','predicted_Y','predicted_Z'),coefficients):
            close(r[name],c,'moment prediction '+name)
        error=max(abs(x-y) for x,y in zip(
            (r['X_over_a'],r['Y'],r['Z_over_a2']),coefficients))
        require(error<previous,'finite-size asymptotic convergence')
        previous=error
    require(previous<5e-10,'smallest-cloud asymptotic agreement')

    for a in (.01,.00001):
        positions=[]
        offsets=[]
        for i,label in enumerate(labels):
            r=grid[a,i]
            np.testing.assert_allclose([r[k] for k in ('label_x','label_y','label_z')],
                                       label,rtol=0,atol=5e-13)
            p0,q0,phi,delta=[r[k] for k in ('p0','q0','phi0','time_offset')]
            require(delta>=0 and delta<.01,'finite time shift')
            # First-order spatial exponential in the cold initial frame.
            for value,linear in zip((p0,q0,phi),(ui+a*ci*label[0],
                                  a*ci*label[2],a*label[1]/ci)):
                require(abs(value-linear)<10*a*a,'initial local frame')
            X,Y,Z=[r[k] for k in ('x','y','z')]
            length=sqrt(X*X+Y*Y+Z*Z)
            sinc=sinh(length)/length if length else 1.
            # Forward map of a spacelike connector in the radial/slice plane.
            p,q=sinc*ci*X,sinc*Z
            D=1+p*p+q*q
            V0,VY=-ui*X,Y
            w=VY*VY-V0*V0
            require(w>=-1e-30,'spacelike slice projection')
            k=sqrt(max(0.,w))
            sigma=asinh(sinc*k/sqrt(D))
            factor=sin(sigma)/k if k else sinc/sqrt(D)
            # Same event from the exact zero-circle-momentum timelike orbit.
            orbit_factor=sin(delta)/sqrt(1+(p0*p0+q0*q0)*cos(delta)**2)
            n0=-sinh(delta)+sinh(T)*cosh(T-delta)*2*sin(phi/2)**2
            nY=cosh(T-delta)*sin(phi)
            for actual,expected,name in (
                    (p,p0*orbit_factor,'radial event'),
                    (q,q0*orbit_factor,'compact event'),
                    (factor*V0,n0,'Fermi simultaneity'),
                    (factor*VY,nY,'azimuthal event')):
                close(actual,expected,name,rel=2e-9,tol=1e-25)
            if label[1]==0:
                require(X==Y==Z==delta==0,'equatorial nodes meet the centre')
            positions.append([X,Y,Z])
            offsets.append(delta)
        coords=np.array(positions)
        centred=coords-coords.mean(axis=0)
        covariance=centred.T@centred/(55*a*a*S)
        np.testing.assert_allclose(covariance,np.diag(np.diag(covariance)),rtol=0,atol=1e-13)
        for name,value in zip(('X','Y','Z'),np.sqrt(np.diag(covariance))):
            close(scan[a,][name],value,'finite covariance '+name,rel=5e-10,tol=1e-22)
        close(scan[a,]['max_time_offset'],max(offsets),'largest synchronization shift')
    print('Finite Fermi audit passed for 8 cloud sizes and 110 spacetime events')


def page(folder):
    html=(folder/'axis_lab.html').read_text(encoding='utf8')
    payload=html.split('const DATA=',1)[1]
    data,end=json.JSONDecoder().raw_decode(payload)
    require(payload[end:].lstrip().startswith(';'),'page payload termination')
    nodes=table(folder,'material_nodes')
    representatives=sorted({int(r['representative']) for r in nodes})
    expected_nodes=[[representatives.index(int(r['representative'])),
                     *[int(r[k]) for k in ('sx','sy','sz','layer')],
                     *[float(r[k]) for k in ('x0','y0','z0')]] for r in nodes]
    require(data['nodes']==expected_nodes,'page node identities')
    history=table(folder,'material_history')
    points={(float(r['omega']),int(r['frame']),int(r['node'])):r
            for r in table(folder,'material_points')}
    links=table(folder,'material_links')
    residence=table(folder,'material_residence')
    require([m['w'] for m in data['materials']]==[.5,2.,8.],'page material grid')
    frame_count=0
    for material in data['materials']:
        w=material['w']
        rows=[r for r in history if float(r['omega'])==w]
        require(len(material['frames'])==len(rows),'page frame count')
        for f,r in zip(material['frames'],rows):
            require(f['t']==float(r['proper']),'page frame clock')
            require(f['ax']==[float(r[k]) for k in ('x','y','z')],'page principal data')
            require(f['minimum']==float(r['smallest']),'page minimum data')
            require([f[k] for k in ('broken','groups','largest')]==
                    [int(r[k]) for k in ('broken','components','largest')],'page graph data')
            recorded=[float(points[w,int(r['frame']),i][k]) for i in representatives
                      for k in ('x','y','z')]
            require(len(f['p'])==len(recorded) and
                    all(type(x) is int for x in f['p']),'page coordinate schema')
            require(max(abs(x/1e6-y) for x,y in zip(f['p'],recorded))<=5.00001e-7,
                    'page coordinate quantization')
            frame_count+=1
        edges=[[int(r['i']),int(r['j']),float(r['broken_at'])] for r in links
               if float(r['omega'])==w]
        require(material['edges']==edges,'page fracture times')
        expected_dwell=[[float(r[k]) for k in ('threshold','one','two','three')]
                        for r in residence if float(r['omega'])==w and
                        float(r['step'])==.00025 and r['control']=='main']
        require(material['dwell']==expected_dwell,'page residence data')
        require(material['thin']==min(range(len(rows)),key=lambda i:float(rows[i]['smallest'])),
                'page minimum frame')
    constants=next(r for r in table(folder,'quantum_constants') if float(r['split'])==.01)
    require(data['A']==float(constants['A']) and data['B']==float(constants['B']),
            'page quantum constants')
    vector=[[int(r['j']),int(r['n']),float(r['eigen']),int(r['physical'])]
            for r in table(folder,'stability_vector')]
    require(data['vectors']==vector,'page physical vector modes')
    cloud=[[float(r[k]) for k in ('spacing','X','Y','Z')] for r in table(folder,'finite')]
    require(data['finite']==cloud,'page finite cloud scales')
    print('Offline payload passed for',frame_count,'material frames and both other routes')


def audit(folder):
    folder=Path(folder)
    audit_axis_material.audit(folder)
    audit_axis_quantum.audit(folder)
    audit_axis_stability.audit(folder)
    finite(folder)
    page(folder)
    print('Round 6 passed for 16 CSV tables (8436 rows) and the offline payload')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path,default=Path('results'),nargs='?')
    audit(cli.parse_args().folder)
