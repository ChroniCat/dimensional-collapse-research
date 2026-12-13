"""A four-dimensional two-scalar source with a straight reduced field trajectory.

Einstein-frame AdS length and asymptotic circle radius are unity. Derivatives
labelled by 1,2 are logarithmic z derivatives. q=log b.
"""
from math import exp, sqrt
import numpy as np
from scipy.integrate import quad

CIRCLE = 0.9
ORTHO = sqrt(1-CIRCLE**2)
DELTA = 1e-4
AMPLITUDE = 60.


def geo(z):
    """Return y,n,f,T,g,n_q. F=1+f, b'^2=T/z², n=d log(f)/d log(z)."""
    y = 1-z*z
    w = DELTA**2/(z*z+DELTA**2)
    n = .5+3.5*w
    n1 = -7*w*(1-w)
    f = AMPLITUDE*z**4/(z*z+DELTA**2)**1.75
    T = 1+y*f
    g = 1-n*y/4-n1*y/(4*n)+z*z/2
    return y, n, f, T, g, -y*n1


def speed(z):
    """Positive -dχ/dz on the exterior."""
    if z == 0:
        return 0.
    _, n, f, T, _, _ = geo(z)
    return sqrt(n*f/T)/(2*z)


def field(z):
    if not 0 <= z <= 1:
        raise ValueError("Require 0 <= z <= 1")
    cuts = [p for p in (DELTA, .001, .01, .1, .9) if p < z]
    return -quad(speed, 0., z, points=cuts, epsabs=2e-13, epsrel=2e-13)[0]


def radius(z):
    return exp(CIRCLE*field(z))


def potential(z):
    """W(χ), W_χ, W_χχ, kinetic coefficient times exp(-4u), normal mass²."""
    y, n, f, T, g, nq = geo(z)
    w = DELTA**2/(z*z+DELTA**2)
    n1 = -7*w*(1-w)
    n2 = 2*(2*w-1)*n1
    g1 = -n1*y/4+n*z*z/2-(n2/n-(n1/n)**2)*y/4+n1*z*z/(2*n)+z*z
    W = -1-f*(1-n*y/4)
    W1 = 2*g*np.sqrt(n*f*T)
    W2 = -4*T*g1-2*g*((n+n1/n)*T+f*(n*y-2*z*z))
    c = CIRCLE
    beta = -W-c*W1/2
    m2 = (-8*W-6*c*W1-c*c*W2)/(2*(1-c*c))
    return W, W1, W2, beta, m2


def reconstructed(z):
    """A and B for V=A(w)exp(-2u)+B(w)exp(-4u) along the wall."""
    chi = field(z)
    u, w = CIRCLE*chi, ORTHO*chi
    W, W1, W2, beta, m2 = potential(z)
    A = exp(2*u)*(W-beta)
    B = exp(4*u)*beta
    return u, w, A, B


def tangent(z):
    """Tangent Rayleigh square completion. Return P_q/P, h, -h_q, G, margin."""
    y, n, f, T, g, nq = geo(z)
    w = DELTA**2/(z*z+DELTA**2)
    k = .5+z*z+(nq/n-y*n)/2
    G = T/(z*z)
    lp = -2*k+y*(1+f-n*y*f/2)/T
    h = 1.5*z*z-y*w
    minus_dh = 3*y*z*z+2*y*w*(1-y*w)
    return lp, h, minus_dh, G, G*(minus_dh-lp*h-h*h)-2.25


def vacuum(ell, outer):
    """Scalar-type KK mass matrix at the *outer* AdS3 x S1 vacuum."""
    if ell < 0 or not isinstance(ell, int) or outer <= 0:
        raise ValueError("Use nonnegative integer harmonics and a positive radius")
    M = 4*CIRCLE**2/ORTHO**2
    beta = 4*CIRCLE/ORTHO
    t = (ell/outer)**2
    return np.array([[t+M, sqrt(t+1)*beta], [sqrt(t+1)*beta, t+4]])
