"""Constrained polar modes with nonzero compact momentum on the normal wall.

The radial coordinate here is X with dX=ds/r². The real amplitudes are
(alpha, j, v, D) after extracting i from the off-diagonal and axion modes.
"""
from math import exp, sqrt
import numpy as np
from solver.normal import CIRCLE as c, ORTHO as d, field, geo, potential


def background(q):
    b = exp(q)
    z = 1/np.hypot(1., b)
    y, n, f, T, g, nq = geo(z)
    y = (b*z)**2
    W, W1, W2, B0, normal = potential(z)
    r = exp(c*field(z))
    J = sqrt(T/y)
    P = sqrt(n*y*f)/2
    up = c*r*r*P
    wp = d*r*r*P
    pp = r*r*J-up
    B = r**4*B0
    Bw = r**4*(4*c*B0-W1-c*W2/2)/d
    A = r*r*(2*W+c*W1/2)
    Aw = r*r*d*W1-Bw/r**2
    Vh = r**4*(-4*W-3*c*W1)+4*up**2
    Vv = r**4*(d*d*W2/2+c*c*normal)+4*wp**2
    return dict(b=b, r=r, up=up, wp=wp, pp=pp, B=B, Bw=Bw, A=A, Aw=Aw, Vh=Vh,
                Vv=Vv, m=r**4/b**2, L=b/r, dq=r*r*J)


def system(q, k):
    """Return drift, potential, separation weight, radial inner-product coefficients."""
    g = background(q)
    a, p, w, B, Bw = (g[key] for key in ('up', 'pp', 'wp', 'B', 'Bw'))
    H = p-a
    S = 2*Bw*w+4*H*B
    R = g['r']**2*g['Aw']+2*Bw-4*a*w
    drift = np.full(4, 2*p)
    drift[3] += Bw*w/B
    V = np.array([[g['Vh'], 4*k*H, R, 0],
                  [4*k*H, g['Vh'], 0, S],
                  [R, 0, g['Vv'], -k*Bw],
                  [0, S/B, -k*Bw/B, 4*B]])+k*k*np.eye(4)
    return drift, V, g['m'], np.array([1., 1., 1., B])


def vacuum(k):
    beta, M = 4*c/d, 4*c*c/d**2
    return np.array([[4., 4*k, beta, 0.],
                     [4*k, 4., 0., 4.],
                     [beta, 0., M, -k*beta],
                     [0., 4., -k*beta, 4.]])+k*k*np.eye(4)


def trial(q):
    """Unconstrained compact test in the original field components (measure dX)."""
    g = background(q)
    w = 1/(1+1e8/(1+exp(2*q)))
    f = max(0., w-.3)**2*max(0., .999-w)
    return np.array([0., 0., 9., 10./sqrt(g['B'])])*f/(g['L']*sqrt(g['dq']))
