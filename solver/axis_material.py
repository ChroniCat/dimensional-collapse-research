"""Bonded FCC microbody in the regular-axis Fermi frame.

Lengths are in initial nearest-neighbour spacings. Proper time is in the
external curvature unit. The centre is a test geodesic released at r=0.9.
"""
from math import pi, sqrt

import numpy as np
from scipy.spatial.distance import pdist

from solver.material import sphere, forces
from solver.orientation import topology


def tide(t, initial=.9):
    t = np.asarray(t)
    ci2 = 1/(1-initial**2)
    C2 = 1+(ci2-1)*np.cos(t)**2
    return np.stack((np.zeros_like(t)-1, -1+2*ci2/C2**2,
                     2/C2-3*ci2/C2**2), axis=-1)


def grid(step, end=pi, frames=129):
    if not np.isfinite((step,end)).all() or step <= 0 or not 0 < end <= pi or frames < 3:
        raise ValueError('Require a positive step and an end in (0, pi]')
    times = np.linspace(0., end, frames)
    if 0 < pi/2 < end and not np.isclose(times, pi/2, atol=1e-14, rtol=0).any():
        times = np.sort(np.r_[times, pi/2])
    count = np.ceil(np.diff(times)/step).astype(int)
    clock = np.concatenate([np.linspace(a,b,n+1)[:-1] for a,b,n in zip(times,times[1:],count)]+[[end]])
    return clock, np.r_[0, np.cumsum(count)]


def run(omega=2., step=.0005, initial=.9, end=pi, frames=129,
        angle=0., kick=0., seed=211, unloaded=False, contact_only=False):
    if not np.isfinite((initial,angle,kick)).all() or not 0 < initial < 1 or kick < 0:
        raise ValueError('Invalid release data')
    net = sphere(omega)
    q = net.q0.copy()
    v = np.zeros_like(q)
    if kick:
        v = np.random.default_rng(seed).normal(size=q.shape)
        v -= v.mean(axis=0)
        v *= kick/np.sqrt((v*v).sum()/len(q))
    p = np.deg2rad(angle)
    c,s = np.cos(p),np.sin(p)
    R = np.array([[c,-s,0.],[s,c,0.],[0.,0.,1.]])
    q,v = q@R.T,v@R.T
    q0 = q.copy()
    norm = float((q0[:,0]**2).sum())
    live = net.bonds.copy() if omega and not contact_only else np.zeros_like(net.bonds)
    first_live = live.copy()
    cap = 2*net.stiffness*(net.failure/pi)**2
    clock,index = grid(step,end,frames)
    K = tide(clock,initial)
    if unloaded:
        K[:] = 0.
    f,U,live = forces(q,net,live)
    acc = K[0]*q+f
    E0 = .5*(v*v).sum()+U
    work = heat = 0.
    breaks = np.full(len(live), np.inf)
    peak_error = peak_work = 0.
    peak_radius = peak_speed = peak_force = step_bound = 0.
    dmin = 1.
    minimum,at_minimum = 1.,0.
    min_axes = np.ones(3)
    max_asymmetry = 0.
    last_axes = None
    below = {e:np.zeros(3) for e in (.01,.05,.1,.2,.5)}
    events = {e:[] for e in below}
    saved=[]
    special=[]
    best=None
    for k,t in enumerate(clock):
        if k:
            h = t-clock[k-1]
            v += (.5*h)*acc
            next_q = q+h*v
            ext = K[k]*next_q
            work += .5*np.sum((next_q-q)*(K[k-1]*q+ext))
            q = next_q
            if omega:
                f,U,keep = forces(q,net,live)
                breaks[live & ~keep] = t
                live = keep
            acc = ext+f
            v += (.5*h)*acc
        dist = pdist(q)
        smallest_gap = float(dist.min())
        dmin = min(dmin,smallest_gap)
        if omega:
            repulsion = .5*net.stiffness*np.maximum(0.,1/dist**2-1.)
            peak_force = max(peak_force,float(repulsion.max()))
        if k:
            rate2 = float(np.max(abs(K[k])))
            if omega:
                stiffness = np.where(dist < 1., net.stiffness/dist**3, net.stiffness*live)
                weighted_degree = np.bincount(net.i,stiffness,len(q))+np.bincount(net.j,stiffness,len(q))
                rate2 += 2*weighted_degree.max()
            step_bound = max(step_bound,h*sqrt(rate2))
        cov = q.T@q/norm
        axes = np.sqrt(np.maximum(np.linalg.eigvalsh(cov),0.))
        d = float(axes[0])
        min_axes = np.minimum(min_axes,np.sqrt(np.diag(cov)))
        improved = d < minimum
        if improved:
            minimum,at_minimum = d,float(t)
        if k:
            for e in below:
                for ax in range(3):
                    left,right = last_axes[ax] <= e,axes[ax] <= e
                    if left == right:
                        below[e][ax] += h*left
                    else:
                        cross = clock[k-1]+h*(e-last_axes[ax])/(axes[ax]-last_axes[ax])
                        if ax == 0:
                            events[e].append(float(cross))
                        below[e][ax] += (t-cross) if right else (cross-clock[k-1])
        last_axes = axes
        speed = float(np.sqrt((v*v).sum(axis=1).max()))
        radius = float(np.sqrt((q*q).sum(axis=1).max()))
        peak_speed,peak_radius = max(peak_speed,speed),max(peak_radius,radius)
        max_asymmetry = max(max_asymmetry,float(np.max(abs(cov-np.diag(np.diag(cov))))))
        kinetic = .5*(v*v).sum()
        heat = cap[first_live & ~live].sum()
        error = float(kinetic+U+heat-E0-work)
        peak_error,peak_work = max(peak_error,abs(error)),max(peak_work,abs(work))
        ordinary = k == index[len(saved)]
        crossed = bool(k and ((last_smallest <= .05) != (d <= .05)))
        if ordinary or improved or crossed:
            frame = dict(proper=float(t),x=float(sqrt(cov[0,0])),y=float(sqrt(cov[1,1])),
                z=float(sqrt(cov[2,2])),smallest=d,order_x=float(np.sum(q[:,0]*q0[:,0])/norm),
                order_z=float(np.sum(q[:,2]*q0[:,2])/norm),broken=int((first_live & ~live).sum()),
                min_gap=smallest_gap,
                kinetic=float(kinetic),elastic=float(U),heat=float(heat),work=float(work),error=error,
                q=q.copy(),v=v.copy(),live=live.copy())
            if ordinary:
                saved.append(frame)
            if improved:
                best = frame
            if crossed:
                special.append(frame)
        last_smallest = d
    if not np.isfinite(q).all():
        raise ArithmeticError('Unresolved trajectory')
    if best is not None:
        special.append(best)
    saved = sorted({r['proper']:r for r in saved+special}.values(), key=lambda r:r['proper'])
    for r in saved:
        count,largest,groups = topology(len(q),net.i,net.j,r['live'])
        r.update(components=count,largest=largest,groups=groups)
    return net,saved,dict(minimum=minimum,at_minimum=at_minimum,min_x=float(min_axes[0]),min_y=float(min_axes[1]),
        min_z=float(min_axes[2]),min_gap=dmin,max_speed=peak_speed,max_radius=peak_radius,
        peak_repulsion=peak_force,step_bound=step_bound,peak_error=peak_error,peak_work=peak_work,
        rel_error=peak_error/max(1.,E0,peak_work),asymmetry=max_asymmetry,
        below=below,events=events,breaks=breaks,steps=len(clock)-1)
