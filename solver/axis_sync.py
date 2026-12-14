"""Finite freely falling clouds in the centre's Fermi frame throughout passage.

The background is fixed at ell=1. Timelike worldlines are exact; the spatial
Fermi exponential is integrated in Cartesian coordinates and inverted by a
batched Newton solve. All offsets are evolved separately from the centre to
avoid subtracting large coordinates near the focus.
"""
from math import atan2, cos, cosh, pi, sin, sinh, sqrt
import numpy as np
from scipy.integrate import solve_ivp

from solver.axis import beam
from solver.axis_finite import initial_points


def centre(time, ri=.9):
    if not 0 <= time <= pi or not 0 < ri < 1:
        raise ValueError('Use 0<=proper time<=pi and 0<ri<1')
    ci,ui=1/sqrt(1-ri*ri),ri/sqrt(1-ri*ri)
    c=cos(time) if abs(time-pi/2)>1e-15 else 0.
    tau=atan2(sin(time),ci*c)
    p,dp=ui*c,-ui*sin(time)
    D=1+p*p
    # Rows are the transported radial, azimuthal and compact basis vectors.
    basis=np.array([[dp/D,ci,0.,0.],
                    [0.,0.,0.,1/(sqrt(D)*cosh(tau))],
                    [0.,0.,sqrt(D),0.]])
    return np.array([tau,p,0.,0.]),np.array([ci/D,dp,0.,0.]),basis


def exponential(time, local, ri=.9, tolerance=3e-12):
    """Return endpoint coordinate offsets, final tangent, and metric norm error."""
    local=np.asarray(local,float)
    if local.ndim!=2 or local.shape[1]!=3:
        raise ValueError('Expected N x 3 local spatial vectors')
    C,_,basis=centre(time,ri)
    v=local@basis
    initial=np.array([np.zeros_like(v),v])
    n=len(local)
    def rhs(_,flat):
        offset,vel=flat.reshape(2,n,4)
        tau,p,q,_=(C+offset).T
        vt,vp,vq,vy=vel.T
        D=1+p*p+q*q
        dot=p*vp+q*vq
        speed2=vp*vp+vq*vq
        ch,sh=np.cosh(tau),np.sinh(tau)
        common=-(speed2/D+D*(vt*vt-ch*ch*vy*vy))
        acc=np.column_stack([-2*dot*vt/D-ch*sh*vy*vy,
                             2*dot*vp/D+p*common,
                             2*dot*vq/D+q*common,
                             -2*(sh/ch*vt+dot/D)*vy])
        return np.array([vel,acc]).ravel()
    scale=max(float(np.max(abs(local))),1e-8)
    sol=solve_ivp(rhs,(0.,1.),initial.ravel(),method='DOP853',
                  rtol=tolerance,atol=scale*tolerance*.02)
    if not sol.success:
        raise ArithmeticError(sol.message)
    offset,vel=sol.y[:,-1].reshape(2,n,4)
    tau,p,q,_=(C+offset).T
    vt,vp,vq,vy=vel.T
    D=1+p*p+q*q
    norm=-D*vt*vt+(vp*vp+vq*vq)/D+D*np.cosh(tau)**2*vy*vy
    error=float(np.max(abs(norm-(local*local).sum(axis=1))))
    return offset,vel,error


def orbit_offset(time, starts, shifts, ri=.9):
    """Exact cold worldlines minus the central event, with stable differences."""
    C,_,_=centre(time,ri)
    tau=C[0]
    p0,q0,phi0=np.asarray(starts).T
    dt=np.asarray(shifts)
    ui=ri/sqrt(1-ri*ri)
    s0=sin(tau)
    c0=cos(tau) if abs(time-pi/2)>1e-15 else 0.
    loss=-2*np.sin(dt/2)**2
    ds=s0*loss+c0*np.sin(dt)
    dc=c0*loss-s0*np.sin(dt)
    s,c=s0+ds,c0+dc
    den=np.sqrt(1+(p0*p0+q0*q0)*s*s)
    base=sqrt(1+ui*ui*s0*s0)
    difference=-(p0-ui)*(p0+ui)*s*s-q0*q0*s*s-ui*ui*ds*(s+s0)
    df=dc/den+c0*difference/(den*base*(den+base))
    factor=c/den
    return np.column_stack([dt,factor*(p0-ui)+ui*df,factor*q0,phi0])


def synchronize(labels, spacing, time, ri=.9, starts=None, tolerance=3e-12):
    """Finite Fermi coordinates and simultaneous coordinate-time shifts.

    Only ell=1 and the first passage/return are supported. The solve requires
    a local convex normal tube and deliberately rejects unconverged events.
    """
    labels=np.asarray(labels,float)
    if not 0 < spacing <= .04:
        raise ValueError('Use a positive spacing no larger than .04')
    if starts is None:
        starts=initial_points(labels,spacing,ri)
    C,U,basis=centre(time,ri)
    b=beam(time,ri)
    guess=labels*np.array([b[k] for k in ('X','Y','Z')])
    unknown=np.column_stack([guess,guess[:,0]*basis[0,0]])
    def residual(u):
        offset,_,_=exponential(time,spacing*u[:,:3],ri,tolerance)
        want=orbit_offset(time,starts,spacing*u[:,3],ri)
        return (offset-want)/spacing
    error=float('inf')
    for iteration in range(10):
        residuals=residual(unknown)
        error=float(np.max(abs(residuals)))
        if error<2e-12:
            break
        step=2e-5
        columns=[]
        for k in range(4):
            plus,minus=unknown.copy(),unknown.copy()
            plus[:,k]+=step
            minus[:,k]-=step
            columns.append((residual(plus)-residual(minus))/(2*step))
        jacobian=np.stack(columns,axis=-1)
        update=np.linalg.solve(jacobian,residuals[:,:,None])[:,:,0]
        unknown-=update
    else:
        raise ArithmeticError(f'Fermi solve failed at t={time}, a={spacing}: {error}')
    q=spacing*unknown[:,:3]
    offset,velocity,norm_error=exponential(time,q,ri,tolerance)
    centred=q-q.mean(axis=0)
    norm=spacing*sqrt(float(np.mean(labels[:,0]**2)))
    covariance=centred.T@centred/(len(labels)*norm*norm)
    principal=np.sqrt(np.maximum(0,np.diag(covariance)))
    singular=np.linalg.svd(centred,compute_uv=False)/(sqrt(len(labels))*norm)
    linear=spacing*guess
    return dict(q=q,shifts=spacing*unknown[:,3],offset=offset,
                principal=principal,singular=singular,covariance=covariance,
                linear=linear,position_error=float(np.max(np.linalg.norm(q-linear,axis=1)))/spacing,
                residual=error,iterations=iteration,norm_error=norm_error)


def local_minimum_coefficients(ri=.9):
    """FCC near-focus expansion: t=pi/2+shift*a², min sZ=thickness*a²."""
    B=sinh(pi/2)*cosh(pi/2)/2
    ci=1/sqrt(1-ri*ri)
    S,T,U=48/55,7/11,107/110
    return dict(shift=B*T/(ci*S),thickness=B*sqrt(U/S-(T/S)**2),
                focus=B*sqrt(U/S))
