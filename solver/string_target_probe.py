"""Canonical target-space fermion probes of the two string endpoints.

The parent and HE9 endpoint have d=3 and d=2 noncompact spatial directions,
respectively, and six periodic spectator circles. These formulas concern the
massless target-space Ramond branch, not the worldsheet mass M(X+).
They do not estimate finite-X+ transition errors or spacetime string loops.
All traces are divided by the spin and E8 color multiplicities.
"""
from fractions import Fraction
from math import ceil, exp, expm1, factorial, floor, gamma, isfinite, log, log1p, pi, sqrt

import numpy as np


def _positive_theta(a):
    nmax = max(1, int(ceil(sqrt(45/a))))
    n = np.arange(1, nmax+1, dtype=float)
    terms = np.exp(-a*n*n)
    positive = float(terms.sum())
    second = float(np.dot(n*n, terms))
    return log1p(2*positive), 2*second/(1+2*positive)


def theta_data(a):
    """Return log(theta), sum(n^2 exp(-a*n^2))/theta, and representation."""
    a = float(a)
    if not isfinite(a) or a <= 0:
        raise ValueError('Positive finite sigma/R^2 required')
    if a >= pi:
        log_theta, moment = _positive_theta(a)
        return dict(log_theta=log_theta, moment=moment, representation='momentum')
    dual = pi*pi/a
    dual_log, dual_moment = _positive_theta(dual)
    return dict(log_theta=.5*log(pi/a)+dual_log,
                moment=.5/a-pi*pi/a**2*dual_moment, representation='winding')


def torus_bounds(a, circles=6):
    """Analytic positive bounds, evaluated as ordinary floating-point numbers."""
    if a <= 0 or circles < 1:
        raise ValueError('Positive diffusion ratio and circle count required')
    q = exp(-a)
    denominator = -expm1(-a)
    log_ratio = log1p(2*q/denominator)
    return dict(relative_heat_bound=expm1(circles*log_ratio),
                dimension_excess_bound=4*circles*a*q*(1+q)/denominator**3)


def heat_probe(noncompact, sigma, radius=4., circles=6):
    """Heat trace of the spatial target Dirac square, per spin/color component."""
    if noncompact not in (2, 3) or not isfinite(sigma) or sigma <= 0 or radius <= 0:
        raise ValueError('d=2 or 3, positive sigma and radius required')
    a = sigma/radius**2
    theta = theta_data(a)
    volume = (2*pi*radius)**circles
    log_zero = -noncompact/2*log(4*pi*sigma)
    log_factor = circles*theta['log_theta']
    excess = 2*circles*a*theta['moment']
    return dict(noncompact=noncompact, sigma=sigma, radius=radius, a=a,
                heat_per_large_volume=exp(log_zero+log_factor),
                heat_per_full_volume=exp(log_zero+log_factor)/volume,
                zero_mode_per_large_volume=exp(log_zero),
                relative_kk_heat=expm1(log_factor), dimension_excess=excess,
                spectral_dimension=noncompact+excess, **torus_bounds(a, circles))


def certificate():
    """Exact rational proof of the sigma>=320 ls^2 endpoint tolerance."""
    lower_exp20 = sum((Fraction(20**k, factorial(k)) for k in range(38)), Fraction())
    q = Fraction(1, 485000000)
    heat = ((1+q)/(1-q))**6-1
    dimension = 480*q*(1+q)/(1-q)**3
    assert lower_exp20 > 485000000
    assert heat < Fraction(25, 10**9)
    assert dimension < Fraction(1, 10**6)
    return dict(diffusion_ratio=20, sigma_over_ls2=320,
                exponential_lower=lower_exp20, q_upper=q,
                relative_heat_upper=heat, dimension_excess_upper=dimension)


def shell_degeneracies(max_square, circles=6):
    """Exact integer degeneracies of sum_i n_i^2, via finite convolution."""
    max_square = int(max_square)
    if max_square < 0 or max_square > 10000 or circles < 1:
        raise ValueError('Require 0<=max_square<=10000 and positive circle count')
    one = [0]*(max_square+1)
    one[0] = 1
    for n in range(1, int(sqrt(max_square))+1):
        one[n*n] = 2
    result = [1]+[0]*max_square
    for _ in range(circles):
        result = [sum(result[k]*one[s-k] for k in range(s+1)) for s in range(max_square+1)]
    return result


def integrated_states(noncompact, energy, radius=4., circles=6):
    """Cumulative eigenvalue count of |H|<=E, per spin/color and large volume.

    A positive-energy physical-polarization convention changes an overall
    multiplicity only. The dimension exponent and thresholds are unchanged.
    """
    if noncompact not in (2, 3) or energy <= 0 or radius <= 0:
        raise ValueError('d=2 or 3 and positive energy and radius required')
    shells = shell_degeneracies(floor((energy*radius)**2), circles)
    ball = pi**(noncompact/2)/gamma(noncompact/2+1)
    factor = ball/(2*pi)**noncompact
    kk_value = 0.
    kk_derivative = 0.
    occupied_shells = 1
    for square, degeneracy in enumerate(shells[1:], start=1):
        available = energy*energy-square/radius**2
        if available <= 0 or degeneracy == 0:
            continue
        occupied_shells += 1
        kk_value += degeneracy*available**(noncompact/2)
        kk_derivative += degeneracy*noncompact*energy*available**(noncompact/2-1)
    value = factor*(energy**noncompact+kk_value)
    derivative = factor*(noncompact*energy**(noncompact-1)+kk_derivative)
    zero = factor*energy**noncompact
    return dict(noncompact=noncompact, energy=energy, radius=radius,
                kk_gap=1/radius, cumulative_per_large_volume=value,
                cumulative_per_full_volume=value/(2*pi*radius)**circles,
                zero_mode_cumulative=zero,
                effective_count_dimension=energy*derivative/value,
                nonzero_kk_relative=kk_value/energy**noncompact, occupied_shells=occupied_shells)


def retarded_wave_2(time, distance):
    """Inside the light cone: scalar wave kernel underlying the 2+1 Dirac kernel."""
    if distance < 0 or time == distance:
        raise ValueError('Nonnegative distance; light-cone singularity is distributional')
    return 0. if time < distance else 1/(2*pi*sqrt(time*time-distance*distance))
