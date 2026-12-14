"""Retarded images of finite cold clouds on the regular axis (ell=1).

The observer is at p=q=0, phi=angle, with proper time tau_o. Direct null
connections are found using the exact conformal dS2 x S2(1/2) product.
Pixels are gnomonic directions on the observer's orthonormal sky, aimed
at the central ray. No brightness, occultation, or material forces are used.
"""
from math import acosh, asin, atanh, cos, cosh, pi, sin, sinh, sqrt
import numpy as np
from scipy.optimize import brentq

from solver.axis_finite import initial_points
from solver.axis_sync import centre


def reception(time, angle=.05, ri=.9):
    """Observer time at which the central emission event is received."""
    if not 0 < angle < .2 or not 0 <= time <= pi or not 0 < ri < 1:
        raise ValueError('Require 0<angle<.2, 0<=time<=pi, and 0<ri<1')
    C,_,_=centre(time,ri)
    te,pe=C[:2]
    beta=np.arctan(abs(pe))
    A,B=cosh(te)*cos(angle),sinh(te)
    discriminant=1-cosh(te)**2*sin(angle)**2
    if A<=abs(B) or discriminant<=0:
        raise ValueError('Central event is beyond this observer\'s future horizon')
    return atanh(B/A)+acosh(cosh(beta)/sqrt(discriminant))


def orbit(tau, start):
    """Exact emitter coordinate, velocity U^tau, and signed sphere latitude."""
    p0,q0,phi0=map(float,start)
    R0=sqrt(p0*p0+q0*q0)
    ci=sqrt(1+R0*R0)
    st,ct=sin(tau),cos(tau)
    den=sqrt(1+R0*R0*st*st)
    p,q=p0*ct/den,q0*ct/den
    beta=asin(R0/ci*ct)
    dbeta=-R0/ci*st/sqrt(1-(R0/ci*ct)**2)
    return np.array([tau,p,q,phi0]),den*den/ci,beta,dbeta


def cone(tau, received, start, angle=.05):
    """Null condition Z_dS - cosh(beta), evaluated without subtracting ones."""
    event,_,beta,_=orbit(tau,start)
    delta=received-tau
    return (2*sinh((delta+beta)/2)*sinh((delta-beta)/2)
            -2*cosh(received)*cosh(tau)*sin((event[3]-angle)/2)**2)


def ray(tau, received, start, angle=.05):
    """Sky direction toward the source and received/emitted frequency ratio."""
    event,ut,beta,dbeta=orbit(tau,start)
    separation=event[3]-angle
    P=sinh(received-tau)-2*sinh(received)*cosh(tau)*sin(separation/2)**2
    Q=-sinh(received-tau)-2*cosh(received)*sinh(tau)*sin(separation/2)**2
    derivative=Q-sinh(beta)*dbeta
    R0=np.linalg.norm(np.asarray(start)[:2])
    radial=np.asarray(start)[:2]/R0 if R0 else np.zeros(2)
    # Components are (p, q, orthonormal phi) at the observer.
    sky=np.r_[sinh(beta)*radial,cosh(tau)*sin(separation)]/P
    ratio=P/(-ut*derivative)
    if tau>=received or P<=0 or derivative>=0 or ratio<=0:
        raise ArithmeticError('Connection is not the future-directed direct image')
    return event,sky,ratio


def image(labels, spacing, time, angle=.05, ri=.9, starts=None):
    """Return every emitter's past-cone event and actual angular screen point."""
    labels=np.asarray(labels,float)
    if (labels.ndim!=2 or labels.shape[1]!=3 or len(labels)<2
            or not np.all(np.isfinite(labels)) or not 0<spacing<=.01):
        raise ValueError('Use N x 3 labels and 0<spacing<=.01')
    if starts is None:
        starts=initial_points(labels,spacing,ri)
    starts=np.asarray(starts,float)
    if starts.shape!=labels.shape or not np.all(np.isfinite(starts)):
        raise ValueError('Initial coordinates must match labels')
    emitted=centre(time,ri)[0][0]
    received=reception(time,angle,ri)
    core=np.array([ri/sqrt(1-ri*ri),0.,0.])
    _,aim,_=ray(emitted,received,core,angle)
    e1=np.array([-aim[2],0.,aim[0]])
    e2=np.array([0.,1.,0.])
    records=[]
    for start in starts:
        width=max(.01,20*spacing)
        for _ in range(8):
            lower=emitted-width
            upper=min(emitted+width,received-1e-12)
            if cone(lower,received,start,angle)>0 and cone(upper,received,start,angle)<0:
                break
            width*=2
        else:
            raise ArithmeticError('Cannot bracket a local retarded image')
        te=brentq(cone,lower,upper,args=(received,start,angle),xtol=2e-14,rtol=1e-14)
        event,sky,frequency=ray(te,received,start,angle)
        denominator=sky@aim
        if denominator<=0:
            raise ArithmeticError('Point lies outside the selected camera hemisphere')
        u,v=sky@e1/denominator,sky@e2/denominator
        records.append((event,sky,frequency,u,v,cone(te,received,start,angle)))
    events=np.array([r[0] for r in records])
    skies=np.array([r[1] for r in records])
    pixels=np.array([[r[3],r[4]] for r in records])
    centered=pixels-pixels.mean(axis=0)
    covariance=centered.T@centered/len(labels)
    rms=np.sqrt(np.maximum(0,np.linalg.eigvalsh(covariance)))
    return dict(received=received,emitted=emitted,events=events,skies=skies,pixels=pixels,
                frequency=np.array([r[2] for r in records]),aim=aim,
                rms=rms,aspect=float(rms[0]/rms[1]),
                emission_span=float(np.ptp(events[:,0])),
                residual=float(max(abs(r[5]) for r in records)),
                null_norm=float(np.max(abs((skies*skies).sum(axis=1)-1))))


def focus_coefficients(angle=.05,ri=.9):
    """Leading focus-image RMS: horizontal~a, vertical~a², aspect~a."""
    S,T=48/55,7/11
    ci=1/sqrt(1-ri*ri)
    observed=reception(pi/2,angle,ri)
    return dict(horizontal=ri*sqrt(S)/(ci*sin(angle)),
                vertical=sqrt(T)/(ci*sin(angle)),aspect=sqrt(T/S)/ri,
                frequency=cosh(pi/2)/(ci*cosh(observed)),
                received=observed)
