"""Controlled M2 comparison: a labelled ball of test particles and three pair couplings."""

import argparse
from pathlib import Path
from math import sqrt

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import qmc

from experiments.run import write
from solver.dynamics import Initial
from solver.ensemble import simulate
from solver.geometry import Plane
from solver.scattering import predict
from validation.flight import plane_time

WALL = Plane(-.6)
TIMES = np.linspace(0., 36., 361)
SEED = 211
WIDTH = .35
COUPLINGS = (-.02, 0., .02)


def ball(n, seed=SEED, profile="symmetric"):
    """Volume-uniform Sobol ball in the entrance chart with a passive three-layer tag."""
    if n < 8 or n & (n-1):
        raise ValueError("Use a power of two >= 8")
    u, a, b, c = qmc.Sobol(4, scramble=True, seed=seed).random_base2(n.bit_length()-1).T
    radius = u**(1/3)
    h = 2*a-1
    radial = .8*radius*np.sqrt(1-h*h)
    z = np.zeros((n, 6))
    z[:, 0] = -5 + radial*np.cos(2*np.pi*b)
    z[:, 1] = radial*np.sin(2*np.pi*b)
    z[:, 2] = .8*radius*h
    if profile == "symmetric":
        z[:, 5] = .075*(2*c-1)
    elif profile == "aligned":
        z[:, 5] = .05
    elif profile == "cold":
        z[:, 5] = 0.
    else:
        raise ValueError("Unknown momentum profile")
    return z, np.digitize(radius, [.5, .8])


def diagnostics(d):
    n = len(d["j"][0])
    return dict(K_drift=np.max(np.abs(d["K"]/d["K"][0]-1)),
                work_per_particle=np.max(np.abs(d["H"]-d["H"][0]-d["work"]))/n,
                J_error=np.max(abs((d["j"]-d["j"][0]).sum(axis=1)))/n,
                py_error=np.max(abs(d["py"].sum(axis=1)-d["py"][0].sum()))/n)


def first_event(t, xi, speed, level, direction):
    """First strict sign crossing, refined with cubic Hermite interpolation."""
    from scipy.optimize import brentq
    a = direction*(xi-level)
    q = np.flatnonzero((a[:-1] < 0) & (a[1:] >= 0))
    if not q.size:
        return np.inf
    i = q[0]
    h = t[i+1]-t[i]
    def segment(s):
        p = (1+2*s)*(1-s)**2*xi[i] + (3-2*s)*s*s*xi[i+1]
        m = s*(1-s)*((1-s)*speed[i]-s*speed[i+1])
        return p+h*m-level
    return t[i]+h*brentq(segment, 0., 1.)


def free_check(n=1024):
    """Compare all particles with M1, including a separate time of flight integral."""
    z, tags = ball(n)
    t = np.linspace(0., 320., 1601)
    d = simulate(z, t, wall=WALL, dt=.025)
    rows = []
    for k, (x, y, angle, px, py, j) in enumerate(z):
        v = WALL.v
        xi = d["x"][:, k]-v*t
        speed = d["px"][:, k]/d["E"][:, k]-v
        left = first_event(t, xi, speed, x, -1)
        right = first_event(t, xi, speed, 10., 1)
        outcome = "unresolved"
        if left < right:
            outcome = "reflect"
        elif right < left:
            outcome = "transmit"
        p = predict(WALL, Initial(x=x, y=y, theta=angle, px=px, py=py, j=j))
        ref_time = plane_time(v, j, x0=x, px=px)
        measured = min(left, right)
        rows.append(dict(tag=tags[k], theory=p.outcome, measured=outcome,
                         error=abs(measured-ref_time) if np.isfinite(measured) else None,
                         reference=ref_time))
    for idx in (-1, 0, 1, 2):
        sub = [a for a in rows if idx == -1 or a["tag"] == idx]
        errors = [a["error"] for a in sub if a["error"] is not None]
        yield dict(region=("all" if idx == -1 else str(idx)), n=len(sub),
                   predicted=sum(a["theory"] == "transmit" for a in sub),
                   measured=sum(a["measured"] == "transmit" for a in sub),
                   unresolved=sum(a["measured"] == "unresolved" for a in sub),
                   mismatch=sum(a["theory"] != a["measured"] for a in sub),
                   max_time=max(a["reference"] for a in sub),
                   max_abs_dt=max(errors, default=None),
                   rms_dt=np.sqrt(np.mean(np.square(errors))) if errors else None,
                   **diagnostics(d))


def metrics(z, tags, d, g, dt, profile, seed):
    """Finite-time occupancy only. No asymptotic scattering label is assigned."""
    n, v = len(z), WALL.v
    xi = d["x"]-v*d["t"][:, None]
    deep, far = xi >= 4, xi <= -4
    last = deep[-1]
    ids3 = cKDTree(z[:, :3]).query(z[:, :3], k=7)[1][:, 1:]
    final_xy = np.stack((d["x"][-1], d["y"][-1]), axis=-1)
    ids2 = cKDTree(final_xy).query(final_xy, k=7)[1][:, 1:]
    overlap = (ids3[:, :, None] == ids2[:, None, :]).any(axis=-1).mean()
    # General energy bound, valid for all angular exchanges and bounded U.
    k = d["K"][0]/n
    umin = min(0., g)*(n-1)/(2*n)
    alpha = sqrt(1-v*v)
    radius_cut = WALL(0, 4., 0.)[0]
    budget = radius_cut*sqrt(((k-umin)/alpha)**2-1)
    actual = np.sum(np.abs(d["j"])*deep, axis=1)/n
    j0 = np.abs(z[:, 5].mean())
    labels = ("core", "middle", "shell")
    counts = {name+"_deep":int(np.sum(last & (tags == i))) for i, name in enumerate(labels)}
    return dict(profile=profile, n=n, seed=seed, g=g, dt=dt, time=d["t"][-1],
                deep=int(last.sum()), transition=int((~last & ~far[-1]).sum()),
                far=int(far[-1].sum()), ever_deep=int(np.any(deep, axis=0).sum()),
                **counts, nn6_overlap=overlap, rms_y=np.std(d["y"][-1]),
                mean_abs_dJ=np.mean(np.abs(d["j"][-1]-z[:, 5])),
                abs_mean_J=j0, deep_J_budget=budget, deep_J_used_max=actual.max(),
                all_deep_excluded=int(j0>budget), **diagnostics(d))


def cases():
    # Locked initial particles across couplings. The first runs also yield trajectories.
    for p in ("symmetric", "aligned", "cold"):
        for g in COUPLINGS:
            yield 128, SEED, p, g, .025, 36
    for p in ("symmetric", "aligned"):
        for g in (-.02, .02):
            for dt in (.05, .0125):
                yield 128, SEED, p, g, dt, 36
            for n, seed in [(64, SEED), (256, SEED), (128, 307), (128, 401)]:
                yield n, seed, p, g, .025, 36
            yield 128, SEED, p, g, .025, 72
    for g in (-.05, -.035, -.01, .01, .035, .05):
        yield 128, SEED, "symmetric", g, .025, 36


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, "m2_free", free_check())
    summaries, particles, history = [], [], []
    for n, seed, profile, g, dt, end in cases():
        z, tags = ball(n, seed, profile)
        d = simulate(z, np.linspace(0, end, 10*end+1), wall=WALL, g=g, dt=dt, sigma=WIDTH)
        row = metrics(z, tags, d, g, dt, profile, seed)
        summaries.append(row)
        print(profile, n, seed, g, dt, end, row["deep"], flush=True)
        if n == 128 and seed == SEED and dt == .025 and end == 36 and g in COUPLINGS:
            xi = d["x"]-WALL.v*d["t"][:, None]
            for i in range(0, len(d["t"]), 10):
                history.append(dict(profile=profile, g=g, t=d["t"][i],
                                    deep=int((xi[i]>=4).sum()), far=int((xi[i]<=-4).sum()),
                                    rms_y=np.std(d["y"][i]), mean_abs_dJ=np.mean(
                                        abs(d["j"][i]-z[:, 5]))))
            if profile == "symmetric":
                for k in range(n):
                    particles.append(dict(id=k, layer=tags[k], g=g, x0=z[k, 0], y0=z[k, 1],
                                          theta0=z[k, 2], j0=z[k, 5], xi=xi[-1, k],
                                          y=d["y"][-1, k], j=d["j"][-1, k]))
    write(folder, "m2_sweep", summaries)
    write(folder, "m2_snapshots", particles)
    write(folder, "m2_history", history)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
