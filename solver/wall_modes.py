"""A spectator Klein-Gordon field on the exterior dS2 slices of two thick walls."""

from functools import lru_cache
from math import (atan2, cosh, exp, expm1, hypot, isfinite, log, pi, remainder,
                  sinh, sqrt)
from numbers import Integral

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from experiments.thick import excursion, factors
from solver.normal import CIRCLE, geo, radius


def profile_data(profile):
    if profile == "thick":
        return factors, 1., lambda z: exp(-excursion(z))
    if profile == "normal":
        return geo, CIRCLE, radius
    raise ValueError("Use profile='thick' or 'normal'")


@lru_cache(maxsize=128)
def level(profile, r):
    """Three-dimensional b at a chosen physical compact radius."""
    law = profile_data(profile)[2]
    if not law(1.) < r < 1.:
        raise ValueError("Target must be strictly between cone and boundary radii")
    z = brentq(lambda z: law(z)-r, 0., 1., xtol=2e-16)
    return sqrt(1-z*z)/z


def coefficients(q, u, m, n, shape, c):
    b = exp(q)
    z = 1/hypot(1., b)
    y, nu, f, T, *_ = shape(z)
    Fq = -nu*y*f
    G = 1+b*b*(1+f)
    Gq = b*b*(2*(1+f)+Fq)
    inv = exp(-2*u)
    W = b*b*((3*(1+f)+Fq)/4 + inv*(m*m+n*n*inv))
    return G, Gq, W, .5*c*y*sqrt(nu*f/T)


def radial(k, n, m=0., profile="thick", targets=(.9, .1, .05), *,
           q_outer=17., q_inner=-19., rtol=2e-11, step=.15):
    """Fast falloff at AdS. Normalize the wave incoming from the cone to amplitude 1.

    q=log b. The cone coordinate is x=q+o(1), dx/dq=G^(-1/2). barrier
    is W after subtracting the universal 1/4. phase is arg(reflected/incoming).
    """
    if (not isinstance(n, Integral) or not all(map(isfinite, (k, m, q_outer, q_inner,
            rtol, step))) or k <= 0 or m < 0 or rtol <= 0 or step <= 0):
        raise ValueError("Require k>0, m>=0, integer n and positive solver parameters")
    shape, c, law = profile_data(profile)
    points = {log(level(profile, r)): r for r in targets}
    if not points or not q_inner < min(points) <= max(points) < q_outer:
        raise ValueError("Place every target inside the integration window")

    def ode(q, state):
        v, p, u = state
        G, Gq, W, uq = coefficients(q, u, m, n, shape, c)
        return p, ((W-k*k)*v-.5*Gq*p)/G, uq

    # Cut the path into pieces. Rescale v and its q derivative together
    # without changing their relative sign, including at oscillatory zeros.
    q = q_outer
    state = (1., -.5-sqrt(1+m*m+n*n), log(law(1/hypot(1., exp(q)))))
    saved, scale = [], 0.
    cuts = set(points) | {q_inner}
    cut_width = min(.75, 3./max(1, abs(n)))
    while q-cut_width > q_inner:
        q -= cut_width
        cuts.add(q)
    q = q_outer
    for end in sorted(cuts, reverse=True):
        sol = solve_ivp(ode, (q, end), state, method="DOP853", max_step=step,
                        rtol=rtol, atol=rtol*1e-3)
        if not sol.success:
            raise ArithmeticError(sol.message)
        v, p, u = map(float, sol.y[:, -1])
        norm = hypot(v, p)
        if not 0 < norm < float("inf"):
            raise ArithmeticError("Radial solution outside floating point range")
        state = (v/norm, p/norm, u)
        q, scale = end, scale+log(norm)
        if q in points:
            W = coefficients(q, u, m, n, shape, c)[2]
            saved.append((points[q], exp(q), W, log(abs(state[0]))+scale, exp(u)))

    v, p, u = state
    G = coefficients(q, u, m, n, shape, c)[0]
    d = sqrt(G)*p/k
    log_in = log(hypot(v, d)/2)+scale
    phase = remainder(2*(atan2(d, v)+k*q), 2*pi)
    return [dict(profile=profile, m=m, n=n, k=k, r=r, b=b, barrier=W,
                 log10_weight=2*(val-log_in)/log(10.), phase=phase,
                 background_error=abs(r-R)) for r, b, W, val, R in saved]


def time_mode(k, ell, state="in", S=20., rtol=3e-12):
    """In/out or Euclidean/out oscillator comparison on a unit dS2 slice."""
    if not isinstance(ell, Integral) or min(k, S, rtol) <= 0 or not all(
            map(isfinite, (k, S, rtol))):
        raise ValueError("Require k>0, integer ell, positive window and tolerance")
    opts = dict(method="DOP853", rtol=rtol, atol=rtol*1e-3, max_step=.15)
    decay = exp(-2*pi*k)
    den = -expm1(-2*pi*k)
    if state == "in":
        a, freq = -S, k
        exact = 4*decay/den**2
    elif state == "euclidean":
        # Regular scalar on a hemisphere in s=log tan(theta/2).
        def cap(s, p):
            return ell**2+(k*k+.25)/cosh(s)**2-p*p
        reg = solve_ivp(cap, (-S, 0.), (float(abs(ell)),), **opts)
        if not reg.success:
            raise ArithmeticError(reg.message)
        a, freq = 0., float(reg.y[0, -1])
        exact = decay/den
    else:
        raise ValueError("Unknown dS2 initial state")

    def ode(t, v):
        return v[1], -(k*k+(ell**2-.25)/cosh(t)**2)*v[0]
    sol = solve_ivp(ode, (a, S), (1/sqrt(2*freq), -1j*sqrt(freq/2)), **opts)
    if not sol.success:
        raise ArithmeticError(sol.message)
    u, p = sol.y
    beta = (k*u[-1]-1j*p[-1])/sqrt(2*k)
    return dict(state=state, k=k, ell=ell, occupation=float(abs(beta)**2),
                exact=exact, wronskian_error=float(max(abs(2*(u*p.conj()).imag-1))))


def radius_bounds(profile):
    """Exact rational bounds needed in the all-k proof, for these two fixed profiles."""
    from fractions import Fraction as Q
    from math import isqrt

    def rough(z):
        # Lower/upper f, and exact logarithmic slope at a dyadic or rational endpoint.
        if profile == "normal":
            d = z*z+Q(1, 10**8)
            f4 = (60*z**4)**4/d**7
            i = isqrt(isqrt(f4*scale**4//1))
            return Q(i, scale), Q(i+1, scale), Q(1, 2)+Q(7, 2*10**8)/d
        f = 100*z*(10000*z/(1+10000*z))**7
        return f, f, 1+7/(1+10000*z)

    if profile not in ("normal", "thick"):
        raise ValueError("Unknown geometry")
    c = Q(9, 10) if profile == "normal" else Q(1)
    scale = 10**22
    lo, hi = Q(0), (Q(31, 4096) if profile == 'normal' else Q(1, 10**5))
    divide = 128
    a = Q(1, 2**48)
    fa, _, na = rough(a)
    for octave in range(48, 0, -1):
        for i in range(divide+1, 2*divide+1):
            b = Q(i, divide*2**octave)
            fb, fb_max, nb = rough(b)
            lower = nb*fa/(1+(1-a*a)*fa)
            upper = na*fb_max/(1+(1-b*b)*fb_max)
            if b <= Q(19, 20):
                lo += c*(b-a)*isqrt(lower*scale**2//1)/(2*b*scale)
            hi += c*(b-a)*(1+isqrt(upper*scale**2//1))/(2*a*scale)
            a, fa, na = b, fb, nb
    if lo <= 3 or hi >= Q(317, 100):
        raise ArithmeticError("Geometry bounds insufficient for the propagation estimate")
    return lo, hi
