"""Matched-contact-law experiments in the fixed regular-axis tidal background.

All powers have the same linear contact stiffness and the same tensile bonds.
The original round-six law is exactly power=1. Lengths are in FCC spacings.
"""
from math import asin, pi, sqrt

import numpy as np
from scipy.spatial.distance import pdist
from scipy.optimize import brentq

from solver.material import sphere
from solver.axis_material import grid, tide
from solver.orientation import topology


def compression(distance, power):
    """Return U/k, U'/k, U''/k on 0<d<=1 for power >= 0.

    The power-zero limit is d-1-log(d). Near contact, a Taylor polynomial
    avoids cancellation of two terms whose sum is quadratic in strain.
    """
    d = np.asarray(distance, dtype=float)
    if not np.isfinite(power) or power < 0 or np.any(~np.isfinite(d)) or np.any(d <= 0) or np.any(d > 1):
        raise ValueError('Use a nonnegative power and contact distances in (0,1]')
    s = d-1.
    ld = np.log(d)
    slope = -np.expm1(-(power+1)*ld)/(power+1)
    curvature = np.exp(-(power+2)*ld)
    if power == 0:
        value = s-ld
    else:
        value = (np.expm1(-power*ld)+power*s)/(power*(power+1))
    # U = integral of the slope; expansion through strain^6.
    a = power+2
    series = s*s*(.5+s*(-a/6+s*(a*(a+1)/24+s*(-a*(a+1)*(a+2)/120
                      +s*a*(a+1)*(a+2)*(a+3)/720))))
    value = np.where(abs(s)<1e-4,series,value)
    return value,slope,curvature


def forces(q, net, active, power):
    """Forces, potential, surviving links, pair distances and Hessian bounds."""
    d = pdist(q)
    if np.min(d) <= 1e-13:
        raise ArithmeticError('Unresolved contact; reduce the integration step')
    keep = active & (d < 1.+net.failure)
    compressed = d < 1.
    tensile = keep & ~compressed
    slopes = np.zeros_like(d)
    curvature = np.zeros_like(d)
    U = 0.
    if np.any(compressed):
        value,slope,second = compression(d[compressed],power)
        U += np.dot(net.stiffness[compressed],value)
        slopes[compressed] = net.stiffness[compressed]*slope
        curvature[compressed] = net.stiffness[compressed]*second
    if np.any(tensile):
        s,k,b = d[tensile]-1,net.stiffness[tensile],net.failure[tensile]
        phase = pi*s/b
        U += np.sum(k*(b/pi)**2*(1-np.cos(phase)))
        slopes[tensile] = k*b/pi*np.sin(phase)
        curvature[tensile] = k
    used = compressed | tensile
    i,j = net.i[used],net.j[used]
    f = (slopes[used]/d[used])[:,None]*(q[j]-q[i])
    a = np.stack([np.bincount(i,u,len(q))-np.bincount(j,u,len(q)) for u in f.T],axis=1)
    return a,float(U),keep,d,curvature,float(np.max(-slopes))


def energy_distance_bound(energy_over_stiffness, power):
    """Logarithm of a conservative positive minimum-distance bound."""
    E = float(energy_over_stiffness)
    if not np.isfinite(E+power) or E < 0 or power < 0:
        raise ValueError('Nonnegative finite energy and power required')
    return -1-E if power == 0 else -np.log1p(power*(1+(power+1)*E))/power


def finite_barrier_collision(energy=3., stiffness=1.):
    """Two-body collision time for U=2k(1-sqrt(d))² and E>2k.

    Both masses are one, the initial separation is one, and the centre of
    mass is at rest. The repulsive force diverges but its potential is finite.
    This is a contrast example, not an evolution rule through a collision.
    """
    if not np.isfinite(energy+stiffness) or stiffness <= 0 or energy <= 2*stiffness:
        raise ValueError('Use k>0 and relative energy E>2k')
    return ((sqrt(energy-2*stiffness)-sqrt(energy))/(2*stiffness)
            +asin(sqrt(2*stiffness/energy))/sqrt(2*stiffness))


def rms_energy_floor(elastic, power, stiffness_min=.175):
    """Numerically invert the FCC mirror-pair Jensen bound at a supplied energy.

    The symbolic inequality is exact; this floating-point inversion is a
    diagnostic, not an outward-rounded enclosure of a physical trajectory.
    """
    if not np.isfinite(elastic+power+stiffness_min) or elastic < 0 or power < 0 or stiffness_min <= 0:
        raise ValueError('Require U>=0, p>=0 and k_min>0')
    E = elastic/(21*stiffness_min)
    if not E:
        return sqrt(7/32)
    def equation(z):
        if power == 0:
            return np.expm1(z)-z-E
        return (np.expm1(-power*z)+power*np.expm1(z))/(power*(power+1))-E
    lo = energy_distance_bound(E,power)
    root = brentq(equation,lo,0,xtol=1e-14,rtol=1e-13)
    return sqrt(7/32)*np.exp(root)


def run(power=1., step=.00025, omega=.5, frames=65, end=pi, safety=None, unloaded=False):
    """Velocity Verlet with a maximum grid step and resolved close contacts.

    Grid endpoints are never skipped. A contact-frequency cap and a relative
    approach cap can subdivide a grid interval. Work is integrated from its
    actual accepted endpoints. No force-stage mutation of the bond graph occurs.
    """
    if safety is None:
        safety = min(.08,80*step)
    if not np.isfinite(power+safety+omega) or power < 0 or not 0 < safety <= .2 or omega <= 0:
        raise ValueError('Use power>=0, omega>0 and 0<safety<=.2')
    net = sphere(omega)
    q,v = net.q0.copy(),np.zeros_like(net.q0)
    norm = float(np.sum(q[:,0]**2))
    active = net.bonds.copy()
    cap = 2*net.stiffness*(net.failure/pi)**2
    breaks = np.full(len(active),np.inf)
    clock,indices = grid(step,end,frames)
    targets = set(clock[indices])
    t = 0.
    force,U,active,dist,curvature,peak_repulsion = forces(q,net,active,power)
    K = np.zeros(3) if unloaded else tide(t)
    acc = K*q+force
    E0 = U
    work = heat = peak_error = peak_work = peak_speed = peak_radius = 0.
    min_gap = float(dist.min())
    minimum,at_minimum = 1.,0.
    min_step,max_rate,asymmetry = step,0.,0.
    below = {e:np.zeros(3) for e in (.01,.05,.1,.2,.5)}
    connected_below = {e:np.zeros(3) for e in below}
    connected_time = 0.
    components = 1
    last_connected = True
    events = {e:[] for e in below}
    saved,special = [],[]
    last_axes = np.ones(3)
    best = None
    accepted = subdivided = 0
    k = 0
    while True:
        cov = q.T@q/norm
        sizes = np.sqrt(np.maximum(np.linalg.eigvalsh(cov),0.))
        small = float(sizes[0])
        improved = small < minimum
        if improved:
            minimum,at_minimum = small,t
        kinetic = float(np.sum(v*v)/2)
        heat = float(np.sum(cap[net.bonds & ~active]))
        error = kinetic+U+heat-E0-work
        peak_error,peak_work = max(peak_error,abs(error)),max(peak_work,abs(work))
        min_gap = min(min_gap,float(dist.min()))
        peak_speed = max(peak_speed,float(np.sqrt(np.max(np.sum(v*v,axis=1)))))
        peak_radius = max(peak_radius,float(np.sqrt(np.max(np.sum(q*q,axis=1)))))
        asymmetry = max(asymmetry,float(np.max(abs(cov-np.diag(np.diag(cov))))))
        crossed = accepted and ((last_axes[0] <= .05) != (small <= .05))
        if t in targets or improved or crossed:
            record = dict(proper=float(t),x=float(sqrt(cov[0,0])),y=float(sqrt(cov[1,1])),
                          z=float(sqrt(cov[2,2])),smallest=small,broken=int((net.bonds & ~active).sum()),
                          min_gap=float(dist.min()),kinetic=kinetic,elastic=U,heat=heat,
                          work=float(work),error=float(error),q=q.copy(),v=v.copy(),live=active.copy())
            if t in targets:
                saved.append(record)
            if improved:
                best = record
            if crossed:
                special.append(record)
        if accepted:
            if last_connected:
                connected_time += h
            for e in below:
                for ax in range(3):
                    left,right = last_axes[ax] <= e,sizes[ax] <= e
                    if left == right:
                        duration = h*left
                    else:
                        crossing = t-h+h*(e-last_axes[ax])/(sizes[ax]-last_axes[ax])
                        if ax == 0:
                            events[e].append(float(crossing))
                        duration = (t-crossing) if right else (crossing-(t-h))
                    below[e][ax] += duration
                    if last_connected:
                        connected_below[e][ax] += duration
        last_axes = sizes
        last_connected = components == 1
        if t == end:
            break
        while clock[k] <= t and k+1 < len(clock):
            k += 1
        gap = float(clock[k]-t)
        degree = np.bincount(net.i,curvature,len(q))+np.bincount(net.j,curvature,len(q))
        rate2 = float(np.max(abs(K))+2*degree.max())
        # Prevent crossing a close pair before the next force evaluation.
        relative = np.linalg.norm(v[net.j]-v[net.i],axis=1)
        approach = float(np.min(dist/np.maximum(relative,1e-100)))
        h = min(gap,safety/sqrt(rate2),1.25*safety*approach)
        if h < gap:
            subdivided += 1
        if t+h == t or h < 1e-14:
            raise ArithmeticError(f'Unresolved step: t={t}, h={h}, gap={gap}, dmin={dist.min()}, rate2={rate2}')
        next_t = float(clock[k]) if h == gap else t+h
        h = next_t-t
        min_step = min(min_step,h)
        max_rate = max(max_rate,h*sqrt(rate2))
        v += .5*h*acc
        next_q = q+h*v
        next_K = np.zeros(3) if unloaded else tide(next_t)
        work += .5*np.sum((next_q-q)*(K*q+next_K*next_q))
        q = next_q
        force,U,keep,dist,curvature,peak = forces(q,net,active,power)
        changed = active & ~keep
        breaks[changed] = next_t
        active = keep
        if np.any(changed):
            components = topology(len(q),net.i,net.j,active)[0]
        acc = next_K*q+force
        v += .5*h*acc
        t,K = next_t,next_K
        peak_repulsion = max(peak_repulsion,peak)
        accepted += 1
    if best is not None:
        special.append(best)
    saved = sorted({row['proper']:row for row in saved+special}.values(),key=lambda row:row['proper'])
    for row in saved:
        count,largest,groups = topology(len(q),net.i,net.j,row['live'])
        row.update(components=count,largest=largest,groups=groups)
    return net,saved,dict(power=float(power),step=float(step),safety=float(safety),omega=float(omega),
        minimum=minimum,at_minimum=at_minimum,min_gap=min_gap,
        peak_repulsion=peak_repulsion,max_speed=peak_speed,max_radius=peak_radius,
        peak_error=peak_error,peak_work=peak_work,rel_error=peak_error/max(1.,E0,peak_work),
        steps=accepted,subdivided=subdivided,min_step=min_step,step_bound=max_rate,asymmetry=asymmetry,
        below=below,connected_below=connected_below,connected_time=connected_time,
        events=events,breaks=breaks)
