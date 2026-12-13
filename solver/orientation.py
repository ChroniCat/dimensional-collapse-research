"""Bond-level topology under rotations about the compact axis of the normal wall."""
from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import pdist

from solver.falling_material import grid
from solver.material import sphere


def start(net, angle, kick=0., seed=0):
    """Noise per unrotated coordinate, centred, without constraining angular momentum."""
    if not np.isfinite((angle, kick)).all() or kick < 0:
        raise ValueError('Invalid initial data')
    p = np.deg2rad(angle)
    c, s = np.cos(p), np.sin(p)
    rot = np.array([[c, s, 0.], [-s, c, 0.], [0., 0., 1.]])
    x = net.q0.copy()
    v = np.zeros_like(x)
    if kick:
        g = np.random.default_rng(seed)
        for a, sigma in ((x, kick/10), (v, kick)):
            u = g.normal(0., sigma, a.shape)
            a += u-u.mean(axis=0)
    return x@rot, v@rot


def topology(n, i, j, live):
    """Connected components include isolates. Canonical ID is smallest node of each."""
    edges = coo_matrix((np.ones(live.sum()), (i[live], j[live])), shape=(n, n))
    count, labels = connected_components(edges, directed=False)
    ids = np.full(count, n)
    np.minimum.at(ids, labels, np.arange(n))
    return count, int(np.bincount(labels).max()), ids[labels]


def measure(angle, size=3, kick=0., seed=0, step=.0005):
    """Velocity Verlet. Candidate list includes all pairs within skin of the cutoff."""
    net = sphere(2., size)
    x, v = start(net, angle, kick, seed)
    n = len(x)
    scale = np.sum(net.q0[:, 0]**2)
    _, clock, load, _ = grid(.9, .05, step, 5*step, 'normal')
    active = net.bonds.copy()
    cap = 2*net.stiffness*(net.failure/np.pi)**2
    failures = np.full(len(active), np.inf)
    last = None
    work, heat, err, peak, speed, extent, rate, drift = [0.]*8
    smallest, gap = np.inf, np.inf
    for k, t in enumerate(clock):
        if k:
            h = t-clock[k-1]
            v += .5*h*a
            old = x
            x = old+h*v
            work += .5*np.sum((x-old)*(old*load[k-1]+x*load[k]))
        # Rebuild before any omitted pair could come within 1.24. A 1.50
        # search radius leaves a .26 skin; the displacement test uses .24.
        if last is None or np.max(np.sum((x-last)**2, axis=1)) >= .12**2:
            chosen = np.flatnonzero((pdist(x) < 1.50) | active)
            ii, jj = net.i[chosen], net.j[chosen]
            stiff, limit = net.stiffness[chosen], net.failure[chosen]
            last = x.copy()
        delta = x[jj]-x[ii]
        lengths = np.sqrt(np.einsum('ij,ij->i', delta, delta))
        dmin = lengths.min() if len(lengths) else np.inf
        if dmin < 1e-10:
            raise ArithmeticError('Unresolved collision')
        if k:
            rate = max(rate, h*sqrt(max(abs(load[k]))+12*(n-1)/min(1., dmin)**3))
        gap = min(gap, dmin)
        broken = (lengths >= 1+limit) & active[chosen]
        if np.any(broken):
            if k == 0:
                raise ValueError('Noise too large for the reference bonds')
            dead = chosen[broken]
            active[dead] = False
            failures[dead] = t
            heat += cap[dead].sum()
        use = (lengths < 1) | active[chosen]
        r, K, u = lengths[use], stiff[use], limit[use]/np.pi
        strain = r-1.
        slope = np.where(r < 1, .5*K*(1-1/r**2), K*u*np.sin(strain/u))
        f = (slope/r)[:, None]*delta[use]
        ii0, jj0 = ii[use], jj[use]
        a = x*load[k]+np.stack([np.bincount(ii0, z, n)-np.bincount(jj0, z, n)
                                for z in f.T], axis=1)
        if k:
            v += .5*h*a
        potential = np.where(r < 1, .5*K*strain**2/r, K*u**2*(1-np.cos(strain/u))).sum()
        energy = .5*np.sum(v*v)+potential+heat
        if not k:
            initial = energy
        err = max(err, abs(energy-initial-work))
        peak = max(peak, abs(work))
        drift = max(drift, max(abs(x.mean(axis=0))))
        centred = x-x.mean(axis=0)
        lam = np.linalg.eigvalsh(centred.T@centred)[0]/scale
        if lam < smallest:
            smallest, at = lam, t
        speed = max(speed, np.max(np.sum(v*v, axis=1)))
        extent = max(extent, np.max(np.sum(x*x, axis=1)))
    if not np.isfinite([energy, work, drift, speed, extent, smallest]).all():
        raise FloatingPointError('Integration failed')
    i, j = net.i[net.bonds], net.j[net.bonds]
    live = active[net.bonds]
    planes = np.rint(net.q0[:, 1]*np.sqrt(2)).astype(int)
    cross = planes[i] != planes[j]
    count, largest, labels = topology(n, i, j, live)
    row = dict(size=size, angle=angle, kick=kick, seed=seed, step=step,
               nodes=n, bonds=len(i), broken=int((~live).sum()), survive_y=int((live & cross).sum()),
               broken_intra=int((~live & ~cross).sum()), components=int(count), largest=largest,
               smallest=sqrt(max(0., smallest)), at_min=at,
               first_break=failures.min() if np.isfinite(failures.min()) else None,
               min_gap=gap, max_speed=sqrt(speed), max_extent=sqrt(extent), centroid=drift,
               step_bound=rate, rel_error=err/max(initial, peak))
    return row, (x, planes, labels, i, j, live, failures[net.bonds])
