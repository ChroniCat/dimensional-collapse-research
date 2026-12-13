"""Straight-wall family at c²=1/2, where the static curvature remains bounded."""
from math import exp, expm1, log, sqrt
from functools import lru_cache
from scipy.integrate import quad


def at(t, end):
    """t = log x, end = log L, L = (1+delta**(-2))**(1/4)."""
    if not 0 <= t <= end or end < log(1.e4)-1.e-12:
        raise ValueError('Require 1 <= x <= L and L >= 10000')
    v = exp(-4*t)
    X = exp(4*(t-end))*expm1(-4*t)/expm1(-4*end)
    y = expm1(4*(t-end))/expm1(-4*end)
    n = .5+3.5*v
    f = .6*exp(t)*expm1(-4*t)**2
    T = 1+y*f
    g = 1-n*y/4+7*v*(1-v)*y/(4*n)+X/2
    return X, y, n, f, T, g


@lru_cache(maxsize=512)
def distance(t, end):
    """Return -u. The substitution removes the narrow layer at the top."""
    if t == 0:
        return 0.
    def speed(h):
        s = max(0., t-h*h)
        y = expm1(-4*((end-t)+h*h))/expm1(-4*end)
        return h*sqrt((1+7*exp(-4*s))/(y*expm1(-4*s)**2+5*exp(-s)/3))
    cuts = []
    h = exp(-end/2)
    while h < min(1., sqrt(t)):
        cuts.append(h)
        h *= 4
    if t > 1:
        cuts.extend((1., sqrt(t-1)))
    return quad(speed, 0., sqrt(t), points=cuts, epsabs=2e-13, epsrel=3e-13,
                limit=250)[0]


def frame(t, end):
    """Curvature at rest plus the positive winding coupling and Ricci eigenvalue."""
    X, y, n, f, T, g = at(t, end)
    r = exp(-distance(t, end))
    F, s = 1+f, sqrt(n*f*T/2)
    v2 = n*y*f/8
    # h*u_s=s/2, u_ss=(g-1)s, u_s^2=v2. No inverse powers of b at the core.
    radial = r*r*(F-4*v2+(.5-g)*s)
    slice_ = r*r*(-F+s-v2)
    mixed = r*r*(s/2-v2)
    circle = r*r*((g-1)*s+2*v2)
    A = r*r*(-2*F+4*v2+g*s)
    B = r**4*(F-2*v2-g*s)
    kretschmann = 4*(2*radial**2+slice_**2+2*mixed**2+circle**2)
    return dict(r=r, A=A, B=B, radial=radial, slice=slice_, mixed=mixed,
                circle=circle, kretschmann=kretschmann)


def comparison(end, X=.25):
    """Release at rest at x=2. Sample the drop where z²=X."""
    if not 0 < X < 1:
        raise ValueError('Use an interior surface')
    start = log(2.)
    t = end+log(X+(1-X)*exp(-4*end))/4
    if t <= start:
        raise ValueError('Target is outside the release radius')
    core, first, target = (frame(s, end) for s in (end, start, t))
    b0 = sqrt((exp(4*end)-16)/15)
    boost = b0*target['r']/first['r']*sqrt(X/(1-X))
    _, y, n, f, _, _ = at(t, end)
    ric = -target['A']+target['r']**2*n*y*f*(boost**2-1)/4
    D = 1/core['r']
    return dict(L=exp(end), D=D, core_A=core['A'], core_K=core['kretschmann'],
                start_r=first['r'], z2=X, r=target['r'], gamma=boost,
                static_K=target['kretschmann'], ric_uu=ric, scaled_ric=ric/D**6)
