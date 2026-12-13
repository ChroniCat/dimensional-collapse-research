"""A local-frame fracture experiment. Length, speed and energy units are a, a and m*a²
in pulse-width units, with a the FCC nearest-neighbour spacing and m the node mass.
"""
from dataclasses import dataclass

import numpy as np
from scipy.spatial.distance import pdist
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


@dataclass(frozen=True)
class Lattice:
    q0: np.ndarray
    layers: np.ndarray
    i: np.ndarray
    j: np.ndarray
    stiffness: np.ndarray
    failure: np.ndarray
    bonds: np.ndarray


def sphere(omega=1., size=3):
    """Three radial layers cut out of an FCC lattice. All particles have equal mass."""
    if not np.isfinite(omega) or omega < 0 or not isinstance(size, int) or size < 3:
        raise ValueError("Need omega >= 0 and integer size >= 3")
    xyz = np.indices((2*size+1,)*3).reshape(3, -1).T-size
    mask = (xyz.sum(axis=1) % 2 == 0) & ((xyz*xyz).sum(axis=1) <= size*size)
    q = xyz[mask]/np.sqrt(2.)
    layers = np.digitize(np.linalg.norm(xyz[mask], axis=1)/size, [.52, .78])
    i, j = np.triu_indices(len(q), 1)
    bonds = np.abs(pdist(q)-1.) < 1e-12
    strength = np.array([1.5, 1., .7])[layers]
    limit = np.array([.24, .19, .14])[layers]
    k = omega**2*np.sqrt(strength[i]*strength[j])
    return Lattice(q, layers, i, j, k, np.minimum(limit[i], limit[j]), bonds)


def launch(net, kick=0., seed=211, spin=0.):
    """Cold start or reproducible agitation with the rigid motions removed, then spin."""
    if not np.isfinite([kick, spin]).all() or kick < 0:
        raise ValueError("Require finite velocities and a nonnegative rms kick")
    q = net.q0
    v = np.zeros_like(q)
    if kick:
        v = np.random.default_rng(seed).normal(size=q.shape)
        v -= v.mean(axis=0)
        inertia = np.eye(3)*(q*q).sum()-q.T@q
        v -= np.cross(np.linalg.solve(inertia, np.cross(q, v).sum(axis=0)), q)
        v *= kick/np.sqrt((v*v).sum()/len(q))
    v += np.cross([0., 0., spin], q)
    return q.copy(), v


def pulse(t, A):
    """Axial tidal eigenvalue in the Fermi frame, plus proper time rate."""
    t = np.asarray(t)
    w = 1/(1+t*t)
    R = np.exp(-A*w)
    L1, L2 = 2*A*t*w**2, 2*A*(1-3*t*t)*w**3
    return R*R*(2*L1*L1+L2), 1/R


def clock(A, dt):
    """Subdivide each 0.1 of wave time so proper-time steps are <= dt."""
    if not np.isfinite([dt, A]).all() or dt <= 0 or not 0 <= A <= 5:
        raise ValueError("Need dt > 0 and 0 <= A <= 5 for this bounded sweep")
    output = np.linspace(-5., 5., 101)
    n = np.ceil(.1*pulse(output[1:51], A)[1]/dt).astype(int)
    n = np.r_[n, n[::-1]]
    t = np.concatenate([np.linspace(t0, t1, m+1)[:-1]
                        for t0, t1, m in zip(output, output[1:], n)] + [output[-1:]])
    tide, rate = pulse(t, A)
    mid = pulse((t[:-1]+t[1:])/2, A)[1]
    h = np.diff(t)*(rate[:-1]+4*mid+rate[1:])/6
    return t, h, tide[:, None]*np.array([-.5, -.5, 1.]), np.r_[0, n.cumsum()]


def forces(q, net, active):
    """Return accelerations, elastic energy and updated links. No rebonding.

    Compressed pairs repel even after fracture. For 0<d-1<failure, only the
    original intact neighbours attract. Break energy is counted separately.
    """
    d = pdist(q)
    if np.min(d) <= 1.e-10:
        raise ArithmeticError("Unresolved overlap. Reduce step size or inspect the model.")
    keep = active & (d < 1.+net.failure)
    pairs = np.flatnonzero((d < 1.) | keep)
    i, j = net.i[pairs], net.j[pairs]
    r, k, b = d[pairs], net.stiffness[pairs], net.failure[pairs]
    strain = r-1.
    phase = np.pi*strain/b
    # Compressed potential k*(r-1)^2/(2*r); tension matched to second order.
    elastic = np.where(r < 1., k*strain*strain/(2*r),
                       k*(b/np.pi)**2*(1-np.cos(phase)))
    slope = np.where(r < 1., .5*k*(1-1/r**2), k*b/np.pi*np.sin(phase))
    f = (slope/r)[:, None]*(q[j]-q[i])
    a = np.stack([np.bincount(i, u, len(q))-np.bincount(j, u, len(q)) for u in f.T], axis=1)
    return a, elastic.sum(), keep


def connectivity(net, active):
    n = len(net.q0)
    i, j = net.i[active], net.j[active]
    adj = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    count, groups = connected_components(adj, directed=False)
    return count, max(np.bincount(groups))/n


def run(A=4., omega=1., kick=0., spin=0., seed=211, dt=.02, size=3,
        coordinate_rest=False, unloaded=False):
    """Velocity Verlet in axial proper time. Sample at t=-5,-4.9,...,5."""
    net = sphere(omega, size)
    t, h, tide, frames = clock(A, dt)
    q, v = launch(net, kick, seed, spin)
    if unloaded:
        tide[:] = 0.  # keep the same proper-time window as the loaded case
    if coordinate_rest:
        # d ln R/d tau = dR/dt. The on-axis transverse metric scale is 1/R.
        start = t[0]
        rate = 2*A*start*np.exp(-A/(1+start**2))/(1+start**2)**2
        v += q*np.array([-rate, -rate, rate])
    cap = 2*net.stiffness*(net.failure/np.pi)**2
    active = net.bonds.copy()
    if omega == 0:
        active[:] = False
    init = active.copy()
    kinetic0 = (v*v).sum()/2
    work = 0.
    out = []
    cracks = []
    acc = tide[0]*q
    elastic = 0.
    if omega:
        f, elastic, active = forces(q, net, active)
        acc += f
    E0 = kinetic0+elastic
    frame = 0
    tau = np.r_[0., np.cumsum(h)]
    for k in range(len(t)):
        if k == frames[frame]:
            components, largest = connectivity(net, active)
            heat = cap[init & ~active].sum()
            kinetic = (v*v).sum()/2
            plane = np.sqrt(np.mean(q[:, 0]**2+q[:, 1]**2)/2)
            z = np.sqrt(np.mean(q[:, 2]**2))
            out.append(dict(t=t[k], tau=tau[k], ratio=z/plane,
                            plane=plane, axial=z, intact=active.sum()/init.sum() if omega else 0.,
                            largest=largest, components=components, heat=heat, work=work,
                            energy_error=kinetic+elastic+heat-E0-work, kinetic=kinetic,
                            elastic=elastic, q=q.copy(), v=v.copy(), live=active.copy()))
            frame += 1
            if frame == len(frames):
                break
        half = .5*h[k]
        v += half*acc
        qnext = q+h[k]*v
        new_ext = tide[k+1]*qnext
        work += .5*np.sum((qnext-q)*(tide[k]*q+new_ext))
        acc = new_ext.copy()
        if omega:
            f, elastic, keep = forces(qnext, net, active)
            acc += f
            if not np.array_equal(active, keep):
                cracks.extend((t[k+1], int(id_)) for id_ in np.flatnonzero(active & ~keep))
                active = keep
        v += half*acc
        q = qnext
        if not np.isfinite(q).all():
            raise FloatingPointError("Unstable trajectory")
    return net, out, cracks
