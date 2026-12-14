"""Audit finite Fermi data by independent canonical Hamilton evolution."""
import argparse
from itertools import product
from math import atan2,cos,cosh,pi,sin,sinh,sqrt
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

from validation.audit import require
from validation.audit_round3 import read,index,close


def initial(labels,a):
    ci=1/sqrt(.19)
    x=np.zeros_like(labels)
    x[:,0]=.9*ci
    mom=a*labels[:,[0,2,1]]*np.array([1/ci,1/ci,ci])
    def rhs(_,flat):
        x,m=flat.reshape(2,-1,3)
        D=1+(x[:,:2]**2).sum(axis=1)
        v=np.column_stack([D[:,None]*m[:,:2],m[:,2]/D])
        f=-(m[:,:2]**2).sum(axis=1)+m[:,2]**2/D**2
        dm=np.column_stack([x[:,:2]*f[:,None],np.zeros(len(x))])
        return np.array([v,dm]).ravel()
    sol=solve_ivp(rhs,(0,1),np.array([x,mom]).ravel(),method='DOP853',rtol=2e-13,atol=2e-16)
    require(sol.success,'initial independent Hamilton solution')
    return sol.y[:len(x)*3,-1].reshape(-1,3)


def endpoint(t,vectors):
    require(0<=t<=pi+1e-11,'recorded proper-time domain')
    t=min(t,pi)
    ci,ui=1/sqrt(.19),.9/sqrt(.19)
    tau=atan2(sin(t),ci*cos(t))
    pc,dp=ui*cos(t),-ui*sin(t)
    D=1+pc*pc
    X,Y,Z=vectors.T
    C=np.zeros((len(vectors),4))
    C[:,0],C[:,1]=tau,pc
    momenta=np.column_stack([-dp*X,ci*X/D,Z/sqrt(D),sqrt(D)*cosh(tau)*Y])
    def rhs(_,flat):
        p,m=flat.reshape(2,-1,4)
        tau,x,y,phi=p.T
        pt,px,py,pf=m.T
        D=1+x*x+y*y
        ch,sh=np.cosh(tau),np.sinh(tau)
        A=-pt*pt+pf*pf/ch**2
        f=-(px*px+py*py)+A/D**2
        velocity=np.column_stack([-pt/D,D*px,D*py,pf/(D*ch**2)])
        dm=np.column_stack([pf*pf*sh/(D*ch**3),x*f,y*f,np.zeros(len(x))])
        return np.array([velocity,dm]).ravel()
    sol=solve_ivp(rhs,(0,1),np.array([C,momenta]).ravel(),method='DOP853',rtol=2e-13,atol=2e-16)
    require(sol.success,'four-dimensional Hamilton solution')
    return sol.y[:len(vectors)*4,-1].reshape(-1,4)


def audit(folder):
    folder=Path(folder)
    history=read(folder,'axis_sync_history',198,
                 'spacing proper X Y Z linear_X linear_Y linear_Z position_error event_residual norm_error max_time_shift')
    points=read(folder,'axis_sync_points',660,'spacing proper node x y z shift')
    minima=read(folder,'axis_sync_minimum',6,
                'spacing shift predicted_shift proper min_Z Z_over_a2 predicted_Z focus_Z X Y residual')
    labels=np.array([q for q in product(range(-3,4),repeat=3)
                     if sum(q)%2==0 and sum(x*x for x in q)<=9],dtype=float)/sqrt(2)
    ci,ui=1/sqrt(.19),.9/sqrt(.19)
    S,T,V=48/55,7/11,107/110
    B=sinh(pi/2)*cosh(pi/2)/2
    for a in (.01,.001,.00001):
        rows=[r for r in history if r['spacing']==a]
        require(len(rows)==66,'history time count')
        for r in rows:
            t=r['proper']
            phase=min(t,pi)
            tau=atan2(sin(phase),ci*cos(phase))
            D=1+ui*ui*cos(t)**2
            expected=(abs(cos(t)),sqrt(D)*cosh(tau)/ci,abs(ci*cos(t))/sqrt(D))
            for k,v in zip(('X','Y','Z'),expected):
                close(r['linear_'+k],v,'linear response '+k,tol=3e-12)
                require(r[k]>0,'positive measured variance')
                require(abs(r[k]-v)<=r['position_error']/sqrt(S)+1e-10,'RMS perturbation bound')
            require(r['event_residual']<2e-12,'shooting residual')
            require(r['norm_error']<1e-10*a*a,'norm conservation')
        start=initial(labels,a)
        clocks=sorted({r['proper'] for r in points if r['spacing']==a})
        require(len(clocks)==4,'node time count')
        for t in clocks:
            records=sorted([r for r in points if r['spacing']==a and r['proper']==t],key=lambda r:r['node'])
            require([r['node'] for r in records]==list(range(55)),'node coverage')
            q=np.array([[r[k] for k in ('x','y','z')] for r in records])
            shifts=np.array([r['shift'] for r in records])
            phase=min(t,pi)
            C=atan2(sin(phase),ci*cos(phase))
            tau=C+shifts
            f=np.cos(tau)/np.sqrt(1+(start[:,:2]**2).sum(axis=1)*np.sin(tau)**2)
            target=np.column_stack([tau,start[:,:2]*f[:,None],start[:,2]])
            # Recorded times have 13 significant digits, limiting small-cloud
            # focus endpoint precision independently of the integrator.
            np.testing.assert_allclose(endpoint(t,q),target,rtol=0,atol=4e-12)
            centered=q-q.mean(axis=0)
            covariance=centered.T@centered/(55*a*a*S)
            np.testing.assert_allclose(covariance,np.diag(np.diag(covariance)),rtol=0,atol=4e-11)
            r=next(r for r in rows if r['proper']==t)
            for k,v in zip(('X','Y','Z'),np.sqrt(np.diag(covariance))):
                close(r[k],v,'recorded covariance '+k,rel=1e-9,tol=1e-20)
    for r in minima:
        a=r['spacing']
        close(r['predicted_shift'],B*T/(ci*S),'time shift coefficient')
        close(r['predicted_Z'],B*sqrt(V/S-(T/S)**2),'minimum coefficient')
        close(r['proper'],pi/2+r['shift']*a*a,'near-focus time')
        close(r['Z_over_a2'],r['min_Z']/a**2,'minimum scaling')
        require(r['min_Z']<r['focus_Z'] and r['min_Z']>0,'delayed thinner event')
        require(abs(r['Z_over_a2']-r['predicted_Z'])<18*a*a+1e-7,'asymptotic thickness')
    print('Finite synchronization audit passed: 198 frames, 660 nodes and 6 minimum events')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,nargs='?',default=Path('results'))
    audit(parser.parse_args().folder)
