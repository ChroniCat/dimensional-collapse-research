"""M2: canonical test particles in a prescribed translating geometry (c=m=1).

The smooth, instantaneous pair potential is a lab-frame model assumption.
Its periodic distance proxy is not the spacetime geodesic distance. A negative
g gives bounded attraction and positive g gives repulsion. There is neither
a hard core nor any gravitational backreaction.
"""

from math import ceil, isfinite

import numpy as np
from scipy.spatial.distance import cdist

from .geometry import Plane


def _plane(t, x, wall):
    """Vectorized version of Plane.__call__, returning R and its spatial slope."""
    if wall is None:
        return np.ones_like(x), np.zeros_like(x)
    s = (x - wall.v*t) / wall.width
    q = np.exp(-2*np.abs(s))
    R = wall.r + (1-wall.r)*np.where(s >= 0, q, 1.)/(1+q)
    Rx = -2*(1-wall.r)*q/(wall.width*(1+q)**2)
    return R, Rx


def _pairs(x, y, theta, R, g, sigma):
    """Return total U and -partial U with respect to x|R, y, theta, and R.

    With d² = dx²+dy²+2 Ri Rj(1-cos(delta theta)), define
    U = sum_{i<j} (g/N) exp(-d²/(2 sigma²)). A single symmetric matrix W of
    pair energies divided by sigma² suffices for all four gradients.
    """
    c, s = np.cos(theta), np.sin(theta)
    a, b = R*c, R*s
    # The squared chord in (R cos theta, R sin theta) includes dR²; remove it.
    points = np.column_stack((x, y, a, b))
    W = cdist(points, points, "sqeuclidean")
    W -= np.square(R[:, None]-R)
    np.maximum(W, 0., out=W)  # roundoff only
    W *= -0.5 / sigma**2
    np.exp(W, out=W)
    np.fill_diagonal(W, 0.)
    W *= g / (len(R)*sigma**2)
    # Moments of particle j around each particle i. No derivative of R omitted.
    moments = np.column_stack((np.ones_like(R), x, y, R, a, b))
    w, wx, wy, wr, wa, wb = (W @ moments).T
    U = 0.5 * sigma**2 * w.sum()
    return U, x*w-wx, y*w-wy, b*wa-a*wb, wr-c*wa-s*wb


def _rates(t, state, wall, g, sigma):
    """Return canonical rates, external power, radii, one-body energies and U."""
    x, y, theta, px, py, j = state.T
    R, Rx = _plane(t, x, wall)
    angular = j/R
    E = np.sqrt(1 + px*px + py*py + angular*angular)
    rates = np.empty_like(state, dtype=float)
    rates[:, 0] = px/E
    rates[:, 1] = py/E
    rates[:, 2] = (angular/E)/R
    radial_force = angular*rates[:, 2]  # -partial E_i / partial R_i
    if g != 0 and len(R) > 1:
        U, fx, fy, torque, fr = _pairs(x, y, theta, R, g, sigma)
        radial_force += fr
        rates[:, 3] = fx + radial_force*Rx
        rates[:, 4] = fy
        rates[:, 5] = torque
    else:
        U = 0.
        rates[:, 3] = radial_force*Rx
        rates[:, 4:] = 0.
    # Work due to explicit time dependence only: R_t = -v R_x.
    power = (0. if wall is None else wall.v) * np.dot(radial_force, Rx)
    return rates, power, R, E, U


def simulate(state0, times, *, wall=Plane(-.6), g=0., sigma=.35, dt=.05):
    """Sample an ensemble at requested lab times from 0 with RK4 steps <= dt.

    Use wall=None as the exactly flat, constant R=1 control.
    Input rows are x, y, unwrapped theta, px, py, J. Use lengths/time in units
    of the large radius, g in rest energies, and positive Gaussian width sigma.
    x,y,theta,px,py,j,R,E have shape (len(times), N). U,H,K,work are totals
    at each time, with K = H - v sum(px) (no Lorentz factor). E excludes U.
    Cost is linear in N for g=0, quadratic otherwise. Check dt convergence,
    especially if the compact radius or interaction width is small.
    """
    if wall is not None and not isinstance(wall, Plane):
        raise TypeError("simulate requires a translating or static Plane")
    if not (isfinite(g) and isfinite(sigma) and sigma > 0 and isfinite(dt) and dt > 0):
        raise ValueError("Require finite g, sigma, dt with sigma, dt > 0")
    z = np.array(state0, dtype=float, copy=True, order="C")
    t = np.array(times, dtype=float, copy=True)
    if z.ndim != 2 or z.shape[1] != 6 or not len(z) or not np.isfinite(z).all():
        raise ValueError("state0 must have finite shape (N, 6) for N >= 1")
    if (t.ndim != 1 or not len(t) or t[0] != 0 or not np.isfinite(t).all()
            or np.any(np.diff(t) <= 0)):
        raise ValueError("times must increase strictly from zero")
    nt, n = len(t), len(z)
    out = {k: np.empty((nt, n)) for k in ("x", "y", "theta", "px", "py", "j", "R", "E")}
    out["t"] = t
    out["U"] = np.empty(nt)
    out["work"] = np.zeros(nt)
    work = 0.
    args = wall, g, sigma
    d1, w1, R, E, U = _rates(0., z, *args)
    for i, ti in enumerate(t):
        if i:
            interval = ti-t[i-1]
            # linspace generates tiny variations in nominally equal intervals.
            steps = max(1, ceil((interval-8*np.spacing(ti)) / dt))
            h = interval / steps
            for k in range(steps):
                start = t[i-1] + k*h
                d2, w2, *_ = _rates(start+h/2, z+(h/2)*d1, *args)
                d3, w3, *_ = _rates(start+h/2, z+(h/2)*d2, *args)
                d4, w4, *_ = _rates(start+h, z+h*d3, *args)
                z += (h/6)*(d1 + 2*(d2+d3) + d4)
                work += (h/6)*(w1 + 2*(w2+w3) + w4)
                d1, w1, R, E, U = _rates(start+h, z, *args)
        if not (np.isfinite(z).all() and np.isfinite(E).all() and isfinite(work+U)):
            raise FloatingPointError(f"Nonfinite state at t={ti}. Check parameters and dt")
        for key, values in zip(("x", "y", "theta", "px", "py", "j"), z.T):
            out[key][i] = values
        out["R"][i], out["E"][i] = R, E
        out["U"][i], out["work"][i] = U, work
    out["H"] = out["E"].sum(axis=1) + out["U"]
    out["K"] = out["H"] - (0. if wall is None else wall.v)*out["px"].sum(axis=1)
    return out
