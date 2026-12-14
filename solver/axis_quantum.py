"""Regular-axis quantum probes and the conformal scalar's full one-loop stress.

The background always has ell=1. The stress calculation uses a massless
conformally coupled scalar, the state continued from S2(1) x S2(1/2), the
no-log boundary at infinity, and zeta renormalization at mu=1 unless specified.
It is a probe result, with no gravitational backreaction.
"""
from functools import lru_cache
from math import exp, isfinite, lgamma, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import eval_jacobi, gammaln, eval_legendre

from solver.axis import orbit

# H(x) = sum_l (2l+1) exp[-x(l(l+1)+1/3)].
# Euler-Maclaurin coefficients, starting with x^-1. The x^0 term vanishes.
_HEAT = np.array([1., 0., 1/90, 8/2835, 5/4536, 148/280665,
                  796801/2627024400, 33533/164189025, 101458319/643095573120,
                  4965045383/36083690673030, 468090936377/3499024550112000,
                  214345889728877/1493864793863442000,
                  2633282237939837/15644838568460774400,
                  14973414003679/69843029323485600,
                  12032144498464682731/40833028663682621184000])


def minimal_mode(r, n, j, mass=0.):
    """Unit norm in integral r d(rho), with signed integer circle harmonic."""
    if not 0 <= r <= 1 or not isinstance(n, int) or n < 0 or not isinstance(j, int) or mass < 0:
        raise ValueError('Invalid mode or radius')
    a = abs(j)
    nu = sqrt(1+mass*mass+a*a)
    logN2 = log(2*(2*n+a+nu+1))+lgamma(n+1)+lgamma(n+a+nu+1)
    logN2 -= lgamma(n+a+1)+lgamma(n+nu+1)
    N = exp(.5*logN2)
    f = N*r**a*(1-r*r)**((1+nu)/2)*eval_jacobi(n,a,nu,1-2*r*r)
    return (1+a+nu+2*n)**2, f, N


def axis_weights(n, mass=0.):
    """Minimal probe. Variance is j=0, each Cartesian gradient uses j=+/-1."""
    if not isinstance(n, int) or n < 0 or mass < 0:
        raise ValueError('Invalid mode')
    nu0, nu1 = sqrt(1+mass*mass), sqrt(2+mass*mass)
    return dict(n=n, mass=mass, field_eigen=(1+nu0+2*n)**2,
                gradient_eigen=(2+nu1+2*n)**2,
                field_weight=(2*n+nu0+1)/pi,
                gradient_weight=2*(2*n+nu1+2)*(n+1)*(n+nu1+1)/pi)


def heat_trace(t, a=1., b=.5, cutoff=52.):
    """Product heat trace and its two log-radius derivatives.

    The cutoff controls the exponentially small sphere tail. The outputs are
    unrenormalized heat traces. Only product_constants performs subtractions.
    """
    if min(t,a,b) <= 0 or not isfinite(t+a+b):
        raise ValueError('Positive heat time and radii required')
    def factor(z):
        l = np.arange(int(sqrt(cutoff/z))+2, dtype=float)
        E = l*(l+1)+1/3
        w = (2*l+1)*np.exp(-z*E)
        return w.sum(), (2*z*E*w).sum()
    A, DA = factor(t/a**2)
    B, DB = factor(t/b**2)
    return np.array([A*B, DA*B, A*DB])


def _coefficients(a, b):
    v = np.zeros((3,2*len(_HEAT)-1))
    for i, c in enumerate(_HEAT):
        for j, d in enumerate(_HEAT):
            term = c*d*a**(-2*(i-1))*b**(-2*(j-1))
            v[:,i+j] += np.array([term, -2*(i-1)*term, -2*(j-1)*term])
    return v


@lru_cache(maxsize=32)
def product_constants(a=1., b=.5, split=.01):
    """Zeta determinant on S2(a) x S2(b), numerical integration plus EM series.

    Zeta(s)=integral t^(s-1)K(t)dt/Gamma(s). There is no t^-1 heat term.
    Results are for mu=1; A and B are mixed Lorentzian stress eigenvalues after
    continuing the first S2 to de Sitter. The finite numbers are numerical,
    not interval-certified. Changing the split tests the small-t treatment.
    """
    if min(a,b) <= 0 or not 0 < split <= .02 or split/min(a,b)**2 > .1:
        raise ValueError('Choose positive radii and a sufficiently short split')
    co = _coefficients(a,b)
    A0, A2 = co[:,0], co[:,2]
    lo = np.array([sum(co[k,i]*split**(i-2)/(i-2) for i in range(3,co.shape[1]))
                   for k in range(3)])
    hi = np.array([quad(lambda t: (heat_trace(t,a,b)[k]-A0[k]/t**2-A2[k])/t,
                              split,1,epsabs=3e-11,epsrel=3e-11)[0]
                   +quad(lambda t:heat_trace(t,a,b)[k]/t,1,80*max(a,b)**2,
                         epsabs=1e-12,epsrel=1e-12)[0] for k in range(3)])
    zp = lo+hi-A0/2+np.euler_gamma*A2
    volume = 16*pi*pi*a*a*b*b
    return dict(a=a,b=b,split=split,zeta0=A2[0],zeta_prime=zp[0],
                derivative_a=zp[1],derivative_b=zp[2],
                A=zp[1]/(4*volume),B=zp[2]/(4*volume),
                heat_trace_anomaly=A2[0]/volume)


def stress(r, mu=1.):
    """Renormalized conformal stress in the original four-dimensional metric.

    Returns energy density and three orthogonal pressures. A multiplies the
    two de Sitter directions; the radial and circle components are B and C.
    The scale mu is measured in inverse external curvature length.
    """
    if not 0 <= r <= 1 or not isfinite(r) or mu <= 0 or not isfinite(mu):
        raise ValueError('Require 0<=r<=1 and positive renormalization scale')
    h = (1-r)*(1+r)
    h2logh = h*h*log(h) if h else 0.
    constants = product_constants()
    # d_a zeta(0)=+1/12, d_b zeta(0)=-1/12 at radii (1,1/2).
    shift = log(mu)/(96*pi*pi)
    Abar, Bbar = constants['A']+shift, constants['B']-shift
    den = 2880*pi*pi
    A = h*h*Abar+(2+4*h+10*h*h-15*h2logh)/den
    B = h*h*Bbar+(2+4*h-30*h*h+15*h2logh)/den
    C = h*h*Bbar+(-6-12*h-6*h*h+15*h2logh)/den
    return dict(r=r,h=h,mu=mu,energy=-A,azimuthal=A,radial=B,circle=C,
                trace=2*A+B+C,anomaly=h*h/(160*pi*pi),
                transverse_difference=B-C)


def product_green(tcut, cosa=1., cosb=1.):
    """Heat-regularized Euclidean Green function on S2(1) x S2(1/2).

    G_tcut=integral_tcut^infinity exp(-tP)dt, finite before coincidence.
    At coincidence it is not a renormalized field square.
    """
    if tcut <= 0 or not (-1 <= cosa <= 1 and -1 <= cosb <= 1):
        raise ValueError('Positive cutoff and sphere cosines required')
    la = np.arange(int(sqrt(52/tcut))+2)
    lb = np.arange(int(sqrt(13/tcut))+2)
    ea, eb = la*(la+1)+1/3, 4*(lb*(lb+1)+1/3)
    eigen = ea[:,None]+eb[None,:]
    wa = (2*la+1)*eval_legendre(la,cosa)
    wb = (2*lb+1)*eval_legendre(lb,cosb)
    return float(wa@(np.exp(-tcut*eigen)/eigen)@wb/(4*pi*pi))


def falling_stress(proper, ri=.9, mu=1.):
    """Stress in the orthonormal frame of the shared zero-circle-speed fall."""
    path=orbit(proper,ri)
    row=stress(path['r'],mu)
    gamma2=row['h']/(1-ri*ri)
    s2=max(0.,gamma2-1.)
    gap=row['radial']-row['azimuthal']
    return dict(proper=proper,r=path['r'],gamma=sqrt(gamma2),
                static_energy=row['energy'],energy=row['energy']+s2*gap,
                radial=row['radial']+s2*gap,azimuthal=row['azimuthal'],
                circle=row['circle'],flux_magnitude=sqrt(gamma2*s2)*abs(gap),
                trace=row['trace'])
