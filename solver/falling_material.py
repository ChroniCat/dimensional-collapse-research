"""A small bonded body on the radial geodesic of the smooth thick wall.
The three axes are radial, azimuthal and compact. Time is the centre clock.
"""
from functools import lru_cache
from math import acosh, exp, log, cosh, sqrt
from scipy.optimize import brentq

import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial.distance import pdist

from experiments.fall import fall, level
from experiments.thick import D, factors
from solver.material import sphere, launch, forces, connectivity


def coefficients(q, u, background="thick"):
    """Return D_rho = d log b / d rho, u_q, K_X, L_rho/L, r_rho/r, r_rhorho/r."""
    b = np.exp(q)
    z = 1/np.sqrt(1+b*b)
    if background == "thick":
        y, n, f, T, _, _ = factors(z)
        nq = 7*D*z*y/(1+D*z)**2
        c = 1.
    elif background == "normal":
        from solver.normal import CIRCLE, geo
        y, n, f, T, _, nq = geo(z)
        c = CIRCLE
    else:
        raise ValueError("Unsupported geometry")
    G = 1+b*b*(1+f)
    v = .5*c*y*np.sqrt(n*f/T)
    Tq = y*f*(2*z*z-n*y)
    vq = v*(2*z*z+.5*(nq/n-n*y-Tq/T))
    w = .5*(2*(G-1)-b*b*n*y*f)/G
    J = np.exp(u-q)*np.sqrt(G)
    Kx = J**2*(vq-(1-v)*w)
    return J, v, Kx, J*(1-v), J*v, J**2*(vq+(w-1+2*v)*v)


def tide(q, u, p, background="thick"):
    """Eigenvalues in the frame carried by the inward observer."""
    J, v, x, A, B, C = coefficients(q, u, background)
    s2 = np.sinh(p)**2
    g2 = 1+s2
    y = (np.exp(2*(u-q))-A*A)*g2-x*s2
    z = C*s2-A*B*g2
    return np.stack([x, y, z], axis=-1)


@lru_cache(maxsize=8)
def path(initial=.9, end=.05, background="thick"):
    """Solve once in rapidity p and retain the radial Jacobi field and proper time."""
    if not .05 <= end < initial < 1.:
        raise ValueError("Require .05 <= end < initial < 1")
    def start_b(r):
        if background == "thick":
            return level(r)["b"]
        if background != "normal":
            raise ValueError("Unsupported geometry")
        from solver.normal import radius
        z = brentq(lambda z: radius(z)-r, 1e-11, 1., xtol=1e-18)
        return sqrt(1-z*z)/z

    bi, be = start_b(initial), start_b(end)
    pmax = acosh(bi*end/(be*initial))

    def rhs(p, state):
        q, u, t, X, P, tau = state
        J, v, x, A, *_ = coefficients(q, u, background)
        rate = 1/(A*np.cosh(p))
        dq = -np.tanh(p)/(1-v)
        return [dq, dq*v, rate, P*rate, X*x*rate, exp(u-q)/A]

    sol = solve_ivp(rhs, (0., pmax), [log(bi), log(initial), 0., 1., 0., 0.],
                    method="DOP853", rtol=1.e-12, atol=1.e-14, max_step=.04,
                    dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.sol, pmax


@lru_cache(maxsize=8)
def anchors(initial=.9, end=.05, background="thick"):
    """The reference centreline and event of the collisionless calculation."""
    if background == "thick":
        return sorted([*fall(initial, end, size=51), *fall(initial, end, events=True)],
                      key=lambda r: r["p"])
    sol, last = path(initial, end, background)
    p0 = list(np.linspace(0., last, 51))
    if sol(last)[3] < 0:
        p0.append(brentq(lambda p: sol(p)[3], 0., last))
    rows = []
    for p in sorted(p0):
        q, u, t, X, P, tau = sol(p)
        rows.append(dict(p=p, proper=t, radius=exp(u), radial=X,
                         azimuthal=cosh(tau)/cosh(p), compact=exp(u)/initial))
    return rows


@lru_cache(maxsize=24)
def grid(initial=.9, end=.05, step=.001, dp=.005, background="thick"):
    if not 0 < step <= .02 or not 0 < dp <= .05:
        raise ValueError("Use positive step <= .02 and dp <= .05")
    sol, last = path(initial, end, background)
    p0 = np.array([r["p"] for r in anchors(initial, end, background)])
    lam = sol(p0)[2]
    n = np.ceil(np.maximum(np.diff(lam)/step, np.diff(p0)/dp)).astype(int)
    while True:
        p = np.concatenate([np.linspace(a, b, m+1)[:-1]
                            for a, b, m in zip(p0, p0[1:], n)]+[[last]])
        q, u, t = sol(p)[:3]
        index = np.r_[0, np.cumsum(n)]
        bad = np.maximum.reduceat(np.diff(t), index[:-1]) > step*(1+1e-10)
        if not bad.any():
            break
        n[bad] = np.ceil(1.2*n[bad]).astype(int)
    if (np.diff(t) <= 0).any():
        raise ArithmeticError("Centre clock must increase")
    return p, t, tide(q, u, p, background), index


def integrate(omega, step=.001, dp=.005, initial=.9, end=.05, kick=0., seed=211,
              unloaded=False, contact_only=False, rotation=0., background="thick"):
    """Velocity Verlet with the same forces and failure energies as the pulse test."""
    net = sphere(omega)
    q, v = launch(net, kick=kick, seed=seed)
    s, c = np.sin(rotation), np.cos(rotation)
    rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    q = q@rot.T
    v = v@rot.T
    q0 = q.copy()
    scale = np.sum(q*q, axis=0)
    active = net.bonds.copy() if omega and not contact_only else np.zeros_like(net.bonds)
    live0 = active.copy()
    cap = 2*net.stiffness*(net.failure/np.pi)**2
    p, t, K, index = grid(initial, end, step, dp, background)
    if unloaded:
        K = np.zeros_like(K)
    f, U, active = forces(q, net, active)
    acc = K[0]*q+f
    E0 = np.sum(v*v)/2+U
    work = 0.
    first = None
    broken_at = np.full(len(active), np.inf)
    peak_error = peak_work = 0.
    min_dist, peak_speed2, peak_radius2 = 1., 0., 0.
    min_spacing_axes = np.ones(3)
    min_projection = 1.
    min_eigenvalue = 1.
    max_local_rate = 0.
    frames = []
    for k in range(len(t)):
        if k:
            h = t[k]-t[k-1]
            v += (.5*h)*acc
            next_q = q+h*v
            ext = K[k]*next_q
            work += .5*np.sum((next_q-q)*(K[k-1]*q+ext))
            q = next_q
            if omega:
                f, U, keep = forces(q, net, active)
                if not np.array_equal(active, keep):
                    if first is None:
                        first = t[k]
                    broken_at[active & ~keep] = t[k]
                active = keep
            acc = ext+f
            v += (.5*h)*acc
        dmin = pdist(q).min()
        min_dist = min(min_dist, dmin)
        if k:
            # Conservative bound on the instantaneous spectral norm of the
            # pair-force Jacobian via maximum degree and the closest approach.
            rate2 = np.max(abs(K[k]))+2*(len(q)-1)*1.5*omega**2/min(1., dmin)**3
            max_local_rate = max(max_local_rate, h*np.sqrt(rate2))
        min_spacing_axes = np.minimum(min_spacing_axes, (q*q).sum(axis=0)/scale)
        min_projection = min(min_projection, np.sum(q[:, 0]*q0[:, 0])/scale[0])
        min_eigenvalue = min(min_eigenvalue, np.linalg.eigvalsh(q.T@q)[0]/scale[0])
        speed2 = np.sum(v*v, axis=1)
        peak_speed2 = max(peak_speed2, speed2.max())
        peak_radius2 = max(peak_radius2, np.sum(q*q, axis=1).max())
        kinetic = .5*speed2.sum()
        heat = cap[live0 & ~active].sum()
        err = kinetic+U+heat-E0-work
        peak_error = max(peak_error, abs(err))
        peak_work = max(peak_work, abs(work))
        if k == index[len(frames)]:
            components, largest = connectivity(net, active)
            rms = np.sqrt((q*q).sum(axis=0)/scale)
            order = (q*q0).sum(axis=0)/scale
            frames.append(dict(p=p[k], proper=t[k], radius=anchors(initial, end, background)[len(frames)]["radius"],
                               radial=rms[0], azimuthal=rms[1], compact=rms[2],
                               order_x=order[0], broken=int((live0 & ~active).sum()),
                               largest=largest, components=components, min_dist=dmin,
                               kinetic=kinetic, elastic=U, heat=heat, work=work, energy_error=err,
                               q=q.copy(), live=active.copy()))
    if not np.isfinite(q).all():
        raise FloatingPointError("Unstable trajectory")
    diag = dict(broken_at=broken_at, steps=len(t)-1, first_break=first, min_dist=min_dist,
                min_x=sqrt(min_spacing_axes[0]), min_y=sqrt(min_spacing_axes[1]),
                min_z=sqrt(min_spacing_axes[2]), min_order_x=min_projection,
                min_principal=sqrt(max(0., min_eigenvalue)), local_step=max_local_rate,
                max_speed=sqrt(peak_speed2), max_radius=sqrt(peak_radius2),
                peak_error=peak_error, peak_work=peak_work,
                rel_error=peak_error/max(peak_work, E0) if peak_work or E0 > 1e-20 else None)
    return net, frames, diag


def sections(q, u, background="thick"):
    """Static orthonormal sectional components R_abab in (01,02,03,12,13,23)."""
    J, v, x, A, B, C = coefficients(q, u, background)
    values = [-x, A*A-np.exp(2*(u-q)), A*B, x, -C, -A*B]
    result = np.zeros((4,)*4, dtype=np.result_type(q, u, float))
    for (i, j), val in zip(zip(*np.triu_indices(4, 1)), values):
        result[i, j, i, j] = result[j, i, j, i] = val
        result[i, j, j, i] = result[j, i, i, j] = -val
    return result


def curvature(q, u, p, tau=0., background="thick"):
    """Full Riemann and covariant derivative in a frame on the reference geodesic.
    All 256 tensor and 1024 derivative components include the local Lorentz boost.
    """
    J, v, x, A, B, C = coefficients(q, u, background)
    R = sections(q, u, background)
    W = np.zeros((4, 4, 4))
    # W[a,b,c] = (nabla_{e_a} e_b)^c
    W[0, 1, 0] = W[0, 0, 1] = A
    W[2, 1, 2], W[2, 2, 1] = A, -A
    W[2, 0, 2] = W[2, 2, 0] = np.tanh(tau)*np.exp(u-q)
    W[3, 1, 3], W[3, 3, 1] = B, -B
    grad = -sum(np.moveaxis(np.tensordot(W, R, axes=(2, k)), 1, k+1) for k in range(4))
    h = 1e-20
    grad[1] += J*sections(q+1j*h, u+1j*h*v, background).imag/h
    g, s = np.cosh(p), np.sinh(p)
    boost = np.eye(4)
    boost[:2, :2] = [[g, -s], [-s, g]]

    def transform(obj):
        for axis in range(obj.ndim):
            obj = np.moveaxis(np.tensordot(boost, obj, axes=(1, axis)), 0, axis)
        return obj

    return transform(R), transform(grad)
