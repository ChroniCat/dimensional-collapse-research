"""Classical circle collapse and scale-dependent spatial dimension.

This is a separate Einstein-vacuum/free-scalar model, not another solution of
the old regular-axis matter action.  Finite time always has three local
spatial directions.  Heat diagnostics freeze one spatial slice.
"""
from fractions import Fraction
from math import cosh, exp, factorial, isfinite, log, pi, sinh, sqrt

import numpy as np
from scipy.integrate import quad


def _positive(**values):
    if any(not isfinite(float(v)) or v <= 0 for v in values.values()):
        raise ValueError('Require positive finite '+', '.join(values))


def power_law_geometry(time, p=Fraction(2, 3), q=Fraction(1, 3),
                       a0=1., b0=1., t0=1.):
    """Orthonormal curvature and 8*pi*G times the required matter source.

    a=a0*(t/t0)^p, b=b0*(t/t0)^(-q), theta has period 2*pi.
    Fraction exponents preserve exact zero curvature/source coefficients.
    General real p,q are accepted, including the flat compact Milne check.
    """
    _positive(time=time, a0=a0, b0=b0, t0=t0)
    if not isfinite(float(p)) or not isfinite(float(q)):
        raise ValueError('Finite power-law exponents required')
    t = float(time)
    a, b = a0*(t/t0)**float(p), b0*(t/t0)**(-float(q))
    total = 2*p-q
    r00 = -(2*p*(p-1)+q*(q+1))
    rp, rc = p*(total-1), -q*(total-1)
    scalar = -r00+2*rp+rc
    rho, pp, pc = r00+scalar/2, rp-scalar/2, rc-scalar/2
    powers = (p, p, -q)
    kretsch = 4*(sum(z*z*(z-1)*(z-1) for z in powers)
                 +sum(powers[i]**2*powers[j]**2
                      for i in range(3) for j in range(i+1, 3)))
    return dict(time=t, p=float(p), q=float(q), a=float(a), b=float(b),
                volume=float(a*a*b), H_plane=float(p)/t, H_circle=-float(q)/t,
                ricci00=float(r00)/t**2, ricci_plane=float(rp)/t**2,
                ricci_circle=float(rc)/t**2, scalar_curvature=float(scalar)/t**2,
                kretschmann=float(kretsch)/t**4,
                source_density=float(rho)/t**2, source_plane=float(pp)/t**2,
                source_circle=float(pc)/t**2,
                nec_plane=float(rho+pp)/t**2, nec_circle=float(rho+pc)/t**2,
                gh_bound=pi*b/2, kk_gap=1/b,
                adiabatic_parameter=max(abs(float(p)), abs(float(q)))*b/t)


def nec_region(q):
    """Complete allowed p interval for p,q>0 in the stated power-law ansatz."""
    if not 0 < q < 1:
        raise ValueError('This interval formula uses 0 < q < 1')
    lower, upper = q*(q+1)/(1-q), 1-q
    return dict(q=float(q), p_lower=float(lower), p_upper=float(upper),
                feasible=int(lower <= upper), wec_p_lower=float(2*q))


def scalar_power(q):
    """Healthy homogeneous massless scalar branch, with 8*pi*G=1.

    phi = amplitude*log(t/t0), p=(1+q)/2.  q=1/3 is the vacuum endpoint.
    """
    if not 0 <= q <= Fraction(1, 3):
        raise ValueError('Canonical scalar branch requires 0 <= q <= 1/3')
    return (1+q)/2, sqrt(float((1+q)*(1-3*q)/2))


def _positive_gaussian_sums(v, tolerance):
    """Sum n>=1 at v>=pi and bound the omitted Gaussian series analytically.

    The returned floating bounds control truncation, not machine rounding.
    """
    s0 = s2 = 0.
    n = 0
    while True:
        k = n+1
        z = exp(-v*(2*k+1))
        first = exp(-v*k*k)
        tail0 = first/(1-z)
        tail2 = first*(k*k/(1-z)+2*k*z/(1-z)**2
                       +z*(1+z)/(1-z)**3)
        theta, weighted = 1+2*s0, 2*s2
        relative = 2*tail0/theta
        dimensional = 2*v*(2*tail2/theta+weighted*2*tail0/theta**2)
        if max(relative, dimensional) <= tolerance:
            return theta, weighted, relative, dimensional, n
        n += 1
        term = exp(-v*n*n)
        s0 += term
        s2 += n*n*term
        if n > 100000:
            raise ArithmeticError('Gaussian expansion did not converge')


def frozen_heat(radius, diffusion_time, tolerance=1e-15):
    """Diagonal R^2 x S^1 heat kernel and its diffusion spectral dimension.

    Includes a Poisson representation for small u=sigma/b^2.  The output is
    an instantaneous spatial diagnostic, not a Lorentzian spacetime kernel.
    """
    _positive(radius=radius, diffusion_time=diffusion_time, tolerance=tolerance)
    if tolerance >= 1:
        raise ValueError('Use a subunit series tolerance')
    u = diffusion_time/radius**2
    dual = u < pi
    v = pi*pi/u if dual else u
    theta, weighted, relative, dimension_error, terms = _positive_gaussian_sums(v, tolerance)
    if dual:
        density = theta/(4*pi*diffusion_time)**1.5
        dimension = 3-2*v*weighted/theta
    else:
        density = theta/(8*pi*pi*radius*diffusion_time)
        dimension = 2+2*u*weighted/theta
    return dict(u=u, heat_density=density, spectral_dimension=dimension,
                relative_series_tail=relative, dimension_series_tail=dimension_error,
                series_terms=terms, poisson=int(dual),
                log_nonzero_heat_norm=-u, nonzero_heat_norm=exp(-u))


def dimension_excess_bound(u):
    """d_s-2 <= this decreasing bound for u>=1, ignoring roundoff."""
    if not isfinite(u) or u < 1:
        raise ValueError('The monotone bound is used only for finite u >= 1')
    z = exp(-u)
    return 4*u*z*(1+z)/(1-z)**3


def coarse_spectral_certificate():
    """Exact rational proof that u>=9 implies 0<d_s-2<1/100."""
    exponential_lower = sum((Fraction(9**k, factorial(k)) for k in range(33)), Fraction())
    z = Fraction(1, 8000)
    upper = 36*z*(1+z)/(1-z)**3
    if not exponential_lower > 8000 or not 0 < upper < Fraction(1, 100):
        raise ArithmeticError('Coarse spectral certificate failed')
    return dict(exponential_partial_sum=exponential_lower, u_threshold=Fraction(9),
                dimension_excess_upper=upper)


def heat_threshold_time(q, b0, diffusion_time, leakage, t0=1.):
    """First t>=t0 for which all later nonzero-mode heat norms <= leakage."""
    _positive(q=q, b0=b0, diffusion_time=diffusion_time, t0=t0)
    if not 0 < leakage < 1:
        raise ValueError('Require 0 < leakage < 1')
    return t0*max(1., (b0*b0*log(1/leakage)/diffusion_time)**(1/(2*float(q))))


def ball_volume(radius, ball_radius):
    """Exact intrinsic ball volume on the flat product R^2 x S^1_b."""
    _positive(radius=radius, ball_radius=ball_radius)
    reach = min(ball_radius, pi*radius)
    return 2*pi*(ball_radius**2*reach-reach**3/3)


def volume_dimension(radius, ball_radius):
    _positive(radius=radius, ball_radius=ball_radius)
    if ball_radius <= pi*radius:
        return 3.
    return 2/(1-(pi*radius/ball_radius)**2/3)


def volume_threshold_time(q, b0, ball_radius, excess, t0=1.):
    """Sufficient and exact ball-growth threshold for 0<excess<1."""
    _positive(q=q, b0=b0, ball_radius=ball_radius, t0=t0)
    if not 0 < excess < 1:
        raise ValueError('Require 0 < volume-dimension excess < 1')
    target = ball_radius/pi*sqrt(3*excess/(2+excess))
    return t0*max(1., (b0/target)**(1/float(q)))


def affine_parameter(time, p=Fraction(2, 3), q=Fraction(1, 3), *,
                     plane_momentum=1., circle_momentum=1., timelike=True,
                     a0=1., b0=1., t0=1.):
    """Proper/affine length from t0 to time, from conserved Killing momenta."""
    _positive(time=time, t0=t0, a0=a0, b0=b0)
    if time < t0:
        raise ValueError('This helper follows the future from t0')
    if not timelike and plane_momentum == circle_momentum == 0:
        raise ValueError('A null tangent cannot have all zero momenta')
    if not all(isfinite(float(z)) for z in (p, q, plane_momentum, circle_momentum)):
        raise ValueError('Finite exponents and momenta required')
    def integrand(t):
        a, b = a0*(t/t0)**float(p), b0*(t/t0)**(-float(q))
        return 1/sqrt(int(timelike)+(plane_momentum/a)**2+(circle_momentum/b)**2)
    return quad(integrand, t0, time, epsabs=2e-11, epsrel=2e-12, limit=300)[0]


def milne_holonomy(rapidity_scale):
    """Parallel transport around the compact Milne circle in an orthonormal frame."""
    _positive(rapidity_scale=rapidity_scale)
    rapidity = 2*pi*rapidity_scale
    return np.array([[cosh(rapidity), -sinh(rapidity)],
                     [-sinh(rapidity), cosh(rapidity)]])


def geodesic_rhs(_, state, p=2/3, q=1/3, a0=1., b0=1., t0=1.):
    """Original diagonal-metric geodesic equation, for validation/experiments."""
    t, _, _, _, ut, ux, uy, uz = state
    a, b = a0*(t/t0)**p, b0*(t/t0)**(-q)
    Ha, Hb = p/t, -q/t
    acceleration = (-a*a*Ha*(ux*ux+uy*uy)-b*b*Hb*uz*uz,
                    -2*Ha*ut*ux, -2*Ha*ut*uy, -2*Hb*ut*uz)
    return np.r_[state[4:], acceleration]
