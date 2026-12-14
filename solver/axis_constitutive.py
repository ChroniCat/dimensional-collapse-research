"""Continuum energy probes for the matched contact kernel.

This is a fixed-total-mass, nonlocal continuum model, not the continuum limit
of the 55-node FCC experiment.  Slab widths are full widths; covariance floors
are normal RMS lengths.  No function here integrates a continuum evolution.
"""
from math import exp, expm1, gamma, isfinite, log, log1p, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import hyp2f1

from solver.axis_contact import compression


A3 = 60*sqrt(pi)/(49*sqrt(7))
AXIS_CONFINEMENT = 3/(1-.9**2)-2


def _slab_domain(width, power):
    if not isfinite(width+power) or not 0 < width <= 1 or not 0 <= power < 3:
        raise ValueError('Use a width in (0,1] and a continuum power in [0,3)')


def contact_value(distance, power):
    """The existing matched compression law, continued by zero above contact."""
    d = np.asarray(distance, dtype=float)
    if not isfinite(power) or power < 0 or np.any(~np.isfinite(d)) or np.any(d <= 0):
        raise ValueError('Positive finite pair distances and nonnegative power required')
    inside = d < 1
    value = np.zeros_like(d)
    value[inside] = compression(d[inside], power)[0]
    return value


def slab_energy(width, power):
    """Exact A*U/(kappa*M**2) of a uniform periodic slab, 0<width<=1.

    The lateral periods are at least 2, and the contact range is 1.  Formula
    branches remove the removable singularities at p=0 and p=2.
    """
    _slab_domain(width, power)
    h, p = width, power
    lh = log(h)
    if p == 0:
        return pi*(1/12+h*h*(lh/12-1/144)-h**3/30)
    if p == 2:
        return pi/6*(-lh+2/3+h*h/4-h**3/15)
    if p < .5:
        D = (p+1)*(2-p)*(3-p)*(4-p)
        second = (-2-17*p+8*p*p-p**3)/(12*D)-2/D*expm1(-p*lh)/p
        return pi*(1/(6*(2-p))+h*h*second-h**3/(30*(p+1)))
    D = p*(p+1)*(3-p)*(4-p)
    q = 2-p
    first = (p-1)*(-p*p+3*p+6)/(6*D)-2/D*expm1(q*lh)/q
    return pi*(first+h*h/(12*p)-h**3/(30*(p+1)))


def slab_plane_gap(width, power):
    """Stable e(width)-e(0), defined only for the finite-sheet range p<2."""
    _slab_domain(width, power)
    h, p = width, power
    if p >= 2:
        raise ValueError('The planar energy is infinite for p>=2')
    if p == 0:
        return pi*(h*h*(log(h)/12-1/144)-h**3/30)
    if p < .5:
        D = (p+1)*(2-p)*(3-p)*(4-p)
        second = (-2-17*p+8*p*p-p**3)/(12*D)-2/D*expm1(-p*log(h))/p
        return pi*(h*h*second-h**3/(30*(p+1)))
    return pi*(-2*h**(2-p)/(p*(p+1)*(2-p)*(3-p)*(4-p))
               +h*h/(12*p)-h**3/(30*(p+1)))


def slope_over_width(log_width, power):
    """e'(h)/h evaluated in log h; the p=0 limit remains well conditioned."""
    p, l = power, log_width
    if not isfinite(p+l) or not 0 <= p < 3 or l > 0:
        raise ValueError('Use p in [0,3) and a finite log width <=0')
    h = exp(l)
    if p == 0:
        return pi*(l/6+5/72-h/10)
    D = (p+1)*(3-p)*(4-p)
    return pi*((p*p-6*p+5)/(6*D)-2/D*expm1(-p*l)/p-h/(10*(p+1)))


def slope_log_derivative(log_width, power):
    """d[e'(h)/h]/d log h, strictly positive on the stated domain."""
    p, l = power, log_width
    if not isfinite(p+l) or not 0 <= p < 3 or l > 0:
        raise ValueError('Use p in [0,3) and a finite log width <=0')
    if p == 0:
        return pi*(1/6-exp(l)/10)
    return pi*(2*exp(-p*l)/((p+1)*(3-p)*(4-p))-exp(l)/(10*(p+1)))


def slab_equilibrium(power, confinement):
    """The unique minimum in 0<h<1 of e(h)+b*h**2/24, when it exists.

    This is a minimum only within the uniform-width family; neither full
    spatial stability nor a dynamical relaxation is asserted.
    """
    p, b = power, confinement
    if not isfinite(p+b) or not 0 <= p < 3 or b <= -12*slope_over_width(0., p):
        raise ValueError('Require finite b above the p-dependent width-one threshold')
    lo = -1.
    while slope_over_width(lo, p)+b/12 > 0:
        lo *= 2
    l = brentq(lambda x: slope_over_width(x, p)+b/12, lo, 0., xtol=2e-13, rtol=1e-14)
    return l, exp(l), slope_log_derivative(l, p)


def slab_quadrature(width, power):
    """Independent radial pair-integral check; it uses no slab primitive.

    The first integral is scaled by h so that its integrable r=0 endpoint is
    resolved even for very small widths.  The slope follows by differentiating
    the integration domain, not by differentiating the closed-form energy.
    """
    _slab_domain(width, power)
    h, p = width, power
    kernel = lambda r: float(contact_value(r, p))
    inside = 2*pi*h*h*quad(lambda x: (x*x-x**3/2)*kernel(h*x), 0., 1.,
                         epsabs=2e-10, epsrel=3e-11, limit=160)[0]
    # A logarithmic variable prevents missing the lower endpoint for p>=2.
    outside = pi*quad(lambda y: exp(2*y)*kernel(exp(y)), log(h), 0.,
                      epsabs=2e-11, epsrel=3e-11, limit=160)[0]
    slope = -2*pi*quad(lambda x: x*x*(1-x)*kernel(h*x), 0., 1.,
                      epsabs=2e-10, epsrel=3e-11, limit=160)[0]
    return inside+outside, slope


def riesz_ceiling(power, energy_bound):
    """I_p <= 2p(p+1)E+(p+1) when continuum contact energy is <=E."""
    if not isfinite(power+energy_bound) or power <= 0 or energy_bound < 0:
        raise ValueError('Positive power and nonnegative finite energy required')
    return 2*power*(power+1)*energy_bound+(power+1)


def explicit_log_floor(power, energy_bound, moment_bound):
    """Log of a strict normal-RMS lower bound from E and tr(cov)<=R**2.

    This analytic floor is deliberately conservative.  Returning its logarithm
    avoids misreporting floating-point underflow as an exactly zero thickness.
    """
    p, R2 = power, moment_bound
    if not isfinite(p+energy_bound+R2) or not 2 <= p < 3 or energy_bound < 0 or R2 <= 0:
        raise ValueError('Use 2<=p<3, E>=0 and R**2>0')
    B = riesz_ceiling(p, energy_bound)
    if p == 2:
        return .5*log(R2)-3*sqrt(5)*R2*B/(2*A3)
    coefficient = 3*sqrt(5)*gamma(p/2)*R2*(p-2)/(2*A3)
    return -float(np.logaddexp((2-p)/2*log(R2), log(coefficient*B)))/(p-2)


def gaussian_riesz_logwidth(power, log_rms, moment_bound):
    """Exact Riesz energy of axial Gaussian with eigenvalues (L²,L²,s²).

    Here s=exp(log_rms), 2L²+s²=moment_bound, and 2<=p<3.  A hypergeometric
    connection formula resolves thin Gaussians; p=2 has an elementary limit.
    """
    p, l, R2 = power, log_rms, moment_bound
    if not isfinite(p+l+R2) or not 2 <= p < 3 or R2 <= 0 or l > .5*log(R2/3)+1e-13:
        raise ValueError('Use 2<=p<3 and 0<s²<=R²/3')
    L2 = (R2-exp(2*l))/2
    lq = min(0., 2*l-log(L2))
    q = exp(lq)
    if q >= .1:
        angular = float(hyp2f1(.5, p/2, 1.5, 1-q))
    elif p == 2:
        u = sqrt(1-q)
        angular = (log1p(u)-.5*lq)/u
    elif p-2 >= 1e-4:
        angular = (gamma(1.5)*gamma(1-p/2)/gamma((3-p)/2)/sqrt(1-q)
                   +exp((1-p/2)*lq)/(p-2)*hyp2f1(1., (3-p)/2, 2-p/2, q))
    else:
        # Avoid cancellation of two 1/(p-2) terms near the logarithmic case.
        def transformed(y):
            log_denominator = float(np.logaddexp(lq, log1p(-q)-y))
            value = -log(2)-y-.5*log(-expm1(-y))-.5*p*log_denominator
            return exp(value)
        pivot = max(1., -lq)
        angular = (quad(transformed, 0., 1., epsabs=1e-9, epsrel=1e-10)[0]
                   +quad(transformed, 1., pivot, epsabs=1e-9, epsrel=1e-10)[0]
                   +quad(transformed, pivot, np.inf, epsabs=1e-9, epsrel=1e-10)[0])
    return 2**(-p)*gamma((3-p)/2)/gamma(1.5)*L2**(-p/2)*float(angular)


def refined_log_floor(power, energy_bound, moment_bound):
    """Numerical inversion of the stronger Gaussian-moment inequality.

    The inequality is exact; this inversion is ordinary floating point, not
    an outward-rounded certificate.  The explicit formula remains the theorem.
    """
    lo = explicit_log_floor(power, energy_bound, moment_bound)
    hi = .5*log(moment_bound/3)
    B = riesz_ceiling(power, energy_bound)
    def equation(l):
        return A3*gaussian_riesz_logwidth(power, l, moment_bound)-B
    if equation(hi) > 0:
        raise ValueError('These energy and moment bounds are inconsistent')
    return brentq(equation, lo, hi, xtol=2e-12, rtol=1e-13)


def periodic_grid_energy(dimension, n, power, side=2.):
    """Fixed unit mass, equal-mass periodic grid; self pairs are omitted.

    Each site has mass n**(-dimension), so U=(1/(2N))*sum_{offset!=0}F(r).
    This finite particle energy can stay finite on an exactly planar grid.
    """
    if dimension not in (2, 3) or not isinstance(n, int) or n < 2 or side < 2:
        raise ValueError('Use dimension 2 or 3, integer n>=2 and side>=2')
    a = np.arange(n)
    a = np.minimum(a, n-a)*side/n
    coordinates = np.meshgrid(*([a]*dimension), indexing='ij', sparse=True)
    distance = np.sqrt(sum(x*x for x in coordinates)).ravel()
    use = (distance > 0) & (distance < 1)
    return float(np.sum(contact_value(distance[use], power)))/(2*n**dimension)


def uniform_grid_continuum_energy(dimension, power):
    """side**dimension*U for a uniform d=2 or d=3 continuum, when finite."""
    if dimension not in (2, 3) or not 0 <= power < dimension:
        raise ValueError('A finite uniform continuum needs 0<=p<dimension')
    return pi/(6*(dimension-power))
