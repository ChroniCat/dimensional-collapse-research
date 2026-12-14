"""Finite freely falling clouds, synchronized in the centre's Fermi frame."""
from math import pi, sinh, cosh, sqrt, asin, asinh, sin, cos
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def initial_points(labels, spacing, ri=.9, ell=1.):
    """Spatial exponential at tau=0. Label axes are radial, azimuthal, compact."""
    q = np.asarray(labels, dtype=float)
    if q.ndim != 2 or q.shape[1] != 3 or not 0 < spacing <= .1 or not 0 < ri < 1:
        raise ValueError('Expected small positive spacing and three label coordinates')
    c = 1/sqrt(1-ri*ri)
    pos = np.zeros_like(q)
    pos[:, 0] = ri*c
    vel = spacing*q[:, [0, 2, 1]]*np.array([c, c, 1/(ell*c)])
    def rhs(_, flat):
        p, v = flat.reshape(2, -1, 3)
        x, dx, f = p[:, :2], v[:, :2], v[:, 2]
        D = 1+(x*x).sum(axis=1)
        dot = (x*dx).sum(axis=1)
        dd = ((2*dot[:, None]*dx-(dx*dx).sum(axis=1)[:, None]*x)/D[:, None]
              +ell*ell*D[:, None]*x*f[:, None]**2)
        return np.array([v, np.column_stack([dd, -2*dot*f/D])]).ravel()
    sol = solve_ivp(rhs, (0., 1.), np.array([pos, vel]).ravel(), method='DOP853',
                    rtol=2e-13, atol=2e-16)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y[:len(q)*3, -1].reshape(-1, 3)


def focus_point(start, ri=.9, ell=1.):
    """Exact endpoint on the Fermi slice at centre proper time pi/2.

    The only numerical root locates the Fermi simultaneity event on the
    particle's exact timelike geodesic. It remains accurate for tiny clouds.
    """
    px, qx, phi = map(float, start)
    T = pi/(2*ell)
    ci, ui = 1/sqrt(1-ri*ri), ri/sqrt(1-ri*ri)
    sh, ch = sinh(T), cosh(T)
    u2 = px*px+qx*qx
    loss = 2*sin(phi/2)**2
    if loss == 0:
        return np.zeros(3), 0., np.zeros(2), 0.
    def quantities(delta):
        h = ell*delta
        factor = sin(h)/sqrt(1+u2*cos(h)**2)
        p, q = px*factor, qx*factor
        D = 1+p*p+q*q
        n0 = -sinh(delta)+sh*cosh(T-delta)*loss
        ny = cosh(T-delta)*sin(phi)
        w = ny*ny-n0*n0
        if w >= 0:
            u = sqrt(w)
            theta = asin(min(1., u))
            g = sinh(ell*theta)/u if u else ell
            z2 = sinh(ell*theta)**2
        else:
            u = sqrt(-w)
            theta = asinh(u)
            g = sin(ell*theta)/u
            z2 = -sin(ell*theta)**2
        return p, q, D, n0, ny, g, z2
    def orthogonal(delta):
        p, _, D, n0, _, g, _ = quantities(delta)
        return sqrt(D)*g*n0+ri*p
    estimate = sh*ch*loss/(1-ri*px/sqrt(1+u2))
    upper = 2*estimate
    while orthogonal(upper) >= 0:
        upper *= 2
        if upper > .5:
            raise ValueError('Outside the local Fermi neighbourhood')
    delta = brentq(orthogonal, 0., upper, xtol=1e-30, rtol=1e-14)
    p, q, D, n0, ny, g, z2 = quantities(delta)
    sn = sqrt(max(0., p*p+q*q+D*z2))
    ratio = asinh(sn)/sn if sn else 1.
    local = ratio*np.array([p/ci, sqrt(D)*g*ny, q])
    return local, delta, np.array([p, q]), orthogonal(delta)


def cloud(labels, spacing, ri=.9, ell=1.):
    start = initial_points(labels, spacing, ri, ell)
    rows = [focus_point(p, ri, ell) for p in start]
    q = np.array([r[0] for r in rows])
    centred = q-q.mean(axis=0)
    normalization = spacing*sqrt(np.mean(np.asarray(labels)[:,0]**2))
    principal = np.sqrt((centred*centred).mean(axis=0))/normalization
    singular = np.linalg.svd(centred, compute_uv=False)/sqrt(len(q))/normalization
    return dict(start=start, q=q, delta=np.array([r[1] for r in rows]),
                principal=principal, singular=singular,
                residual=max(abs(r[3]) for r in rows))


def asymptotics(labels, ri=.9, ell=1.):
    """Coefficients of (a, 1, a²) in the normalized principal RMS scales."""
    q = np.asarray(labels)
    v = np.mean(q[:,0]**2)
    T = pi/(2*ell)
    c = 1/sqrt(1-ri*ri)
    B = sinh(T)*cosh(T)/(2*ell)
    return np.array([ri*B/c*sqrt(np.var(q[:,1]**2)/v),
                     cosh(T)/c, B*sqrt(np.mean(q[:,1]**4*q[:,2]**2)/v)])
