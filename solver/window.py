"""Finite azimuthal resolution and Euclidean compact-minus-cover stress bounds.

The state comparisons are different. Functions ending in 'floor' report lower
bounds for the *magnitude* of a negative pressure difference, not its estimate.
"""
from math import exp, expm1, hypot, isfinite, log, pi, sqrt, tanh
from numbers import Integral

import numpy as np
from scipy.integrate import quad
from scipy.special import exp1, loggamma

from solver.normal import CIRCLE, geo, potential, radius
from solver.wall_modes import level


def equator(k, ell):
    """Squared amplitudes of Y_E and Y_out at tau=0, plus their positive gap."""
    if not isfinite(k) or k <= 0 or not isinstance(ell, Integral):
        raise ValueError("Choose a positive radial k and integer azimuthal mode")
    z = .25+.5*abs(ell)+.5j*k
    euclidean = exp(2*(loggamma(z)-loggamma(z+.5)).real)/4
    gap = euclidean*2*exp(-2*pi*k)/(-expm1(-2*pi*k))
    return euclidean, euclidean/tanh(pi*k), gap


def window_sum(k, sigma, modes=None):
    """Heat window power exp(-sigma² ell²) on the azimuth. Tail is for S_E."""
    if sigma <= 0 or not isfinite(sigma):
        raise ValueError("A positive smoothing width is required")
    if modes is None:
        modes = max(1, int(np.ceil(6/sigma)))
    if not isinstance(modes, Integral) or modes < 1:
        raise ValueError("Need at least one positive angular harmonic")
    # U_(l+2)/U_l from Gamma(z+1)=z Gamma(z).
    u = np.empty(modes+1)
    for parity in (0, 1):
        u[parity] = equator(k, parity)[0]
        j = np.arange(parity, modes-1, 2, dtype=float)
        u[parity+2::2] = u[parity]*np.cumprod(((j+.5)**2+k*k)/((j+1.5)**2+k*k))
    angles = sigma*np.arange(1, modes+1)
    S = u[0]+2*np.sum(u[1:]*np.exp(-angles**2))
    diff = S*2*exp(-2*pi*k)/(-expm1(-2*pi*k))
    return dict(k=k, sigma=sigma, modes=modes, euclidean=S, out_minus_e=diff,
                remainder=S+log(sigma), tail=.5*exp1((sigma*modes)**2))


def wall_floor(outer=.125):
    """Thermal-kernel floor at r=.05 on the normal wall, any 0<=m<=1.

    One dimensionless coefficient per pressure contribution. Divide by (r L)^4.
    """
    if not 0 < outer <= 1/8:
        raise ValueError("Bound certified for 0 < R0 <= 1/8")
    L = 2*pi*outer
    T, a, eps = .75, 2., .05
    eta = T*exp(2*eps)/128**2
    moment = pi*pi/30-(L*L/(4*pi*T))**1.5
    common = moment*(1-2*exp(-a*a/T))*exp(-.004*T)
    theta = common*exp(-2*eps)*(1-.5*sqrt(pi*eta))
    azimuth = common*exp(-4*eps)*(1-1.25*sqrt(pi*eta))/3
    return theta, azimuth


def core_floor(D, F, c, outer=.125, a=3., T=.75):
    """Discard all but the spherical monopole of the compact pressure at the tip."""
    if not (D > 1 and F >= 1 and 0 < c < 1 and outer > 0 and a > 0 and T > 0):
        raise ValueError("Invalid tip parameters")
    growth = 2*c*sqrt(F)/D**2
    upper = exp(growth)/D
    if 4*exp(-2*growth) < a:
        raise ValueError("Insufficient guaranteed optical radius")
    cap = 2*F*upper**4+upper**2
    x = a*a/T
    if x < 2:
        raise ValueError("Use a shorter heat cutoff")
    radial = 1-4*x*exp(-x)*(1+exp(-x))/(1-exp(-x))**3
    moment = pi**2/30-(pi*outer**2/T)**1.5
    if min(radial, moment) <= 0:
        raise ValueError("No positive lower bound with these cutoffs")
    return moment*radial*exp(-T*cap)


def log_contrast(xtip, c):
    """Integrate in log x with a square-root boundary mesh near the tip."""
    if not (xtip >= 100 and 0 < c < 1):
        raise ValueError("Expect large x_tip and 0 < c < 1")
    h = log(xtip)

    def fun(w):
        v = exp(-4*(h-w*w))
        y = expm1(-4*w*w)/expm1(-4*h)
        return 2*w*c*sqrt((.5+3.5*v)/(y*(1-v)**2+5/3*exp(w*w-h)))

    edges = [sqrt(1/xtip)]
    while edges[-1] < .5:
        edges.append(2*edges[-1])
    return quad(fun, 0, sqrt(h), points=edges, epsabs=2e-12,
                epsrel=2e-12, limit=250)[0]


def pressure(case, xtip, outer):
    """Return rigorous formula evaluated with floating inputs on specific backgrounds."""
    cs = {'normal': CIRCLE, 'family': .5, 'critical': 1/sqrt(2)}
    c = cs[case]
    if case == 'normal':
        if xtip != (1+1e8)**.25:
            raise ValueError("Wrong x_tip for normal")
        D = 1/radius(1.)
        F = 1+geo(1.)[2]
        classical = 2*potential(1.)[3]/D**2
    else:
        D = exp(log_contrast(xtip, c))
        v = xtip**-4
        n = (1+7*v)/2
        F = 1+.6*xtip*(1-v)**2
        classical = (2*F-3*c*sqrt(n*(F-1)))/D**2
    coeff = core_floor(D, F, c, outer)
    return record(case, 'tip', outer, xtip, c, D, F, 1/D, classical, coeff, 0.)


def surface(outer):
    b = level('normal', .05)
    z = 1/hypot(1., b)
    D, F = 1/radius(1.), 1+geo(1.)[2]
    theta, azi = wall_floor(outer)
    return record('normal', 'wall', outer, (1+1e8)**.25, CIRCLE, D, F, .05,
                  2*.05**2*potential(z)[3], theta, azi)


def record(case, where, outer, xtip, c, D, F, r, classical, theta, azi):
    L = 2*pi*outer*r
    floor = (theta+azi)/L**4
    return dict(case=case, where=where, outer=outer, x_tip=xtip, c=c, D=D, F_tip=F,
                r=r, circumference=L, classical=classical, theta_floor=theta,
                azi_floor=azi, pressure_floor=floor, relative_floor=8*pi*floor/classical)
