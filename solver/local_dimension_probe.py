"""Compact source/detector probes of the free target Dirac endpoints.

The channel is minus the normalized spin trace of the retarded Cauchy
propagator, smeared with L2 spatial packets and L1 temporal pulses.  It is
an amplitude, not a detection probability.  Exact T6 zero-mode preparation
is the baseline; KK leakage and bounded local potentials have explicit
conditional error budgets.  No finite-quench or quantum-loop estimate is
inferred from these free endpoint calculations.
"""
from dataclasses import dataclass
from math import cos, exp, gamma, isfinite, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import j0, jv, roots_jacobi


@dataclass(frozen=True)
class Protocol:
    radius: float = 1.
    pulse_halfwidth: float = .5
    separation: float = 4.
    delay: float = 8.

    def __post_init__(self):
        values = (self.radius, self.pulse_halfwidth, self.separation, self.delay)
        if not all(isfinite(x) for x in values):
            raise ValueError('Finite protocol parameters required')
        if self.radius <= 0 or self.pulse_halfwidth <= 0 or self.separation < 0:
            raise ValueError('Positive radius/halfwidth and nonnegative separation required')
        if self.delay <= 2*self.pulse_halfwidth:
            raise ValueError('Every detector time must follow every source time')

    @property
    def timelike_margin(self):
        return self.delay-2*self.pulse_halfwidth-self.separation-2*self.radius

    def require_timelike(self):
        if self.timelike_margin <= 0:
            raise ValueError('Require delay-2*halfwidth > separation+2*radius')


def ball_integral(dimension, power):
    """Integral of (1-|x|^2)^power over the unit d-ball."""
    if dimension not in (1, 2, 3) or power < 0:
        raise ValueError('d=1,2,3 and nonnegative power required')
    return pi**(dimension/2)*gamma(power+1)/gamma(power+1+dimension/2)


def spatial_l1_squared(dimension, radius):
    if dimension not in (2, 3) or not isfinite(radius) or radius <= 0:
        raise ValueError('d=2 or 3 and positive radius required')
    return radius**dimension*ball_integral(dimension, 3)**2/ball_integral(dimension, 6)


def spatial_profile(distance, dimension, radius):
    """Nonnegative C2 compact ball profile, normalized in L2(R^d)."""
    spatial_l1_squared(dimension, radius)
    return (max(0., 1-(distance/radius)**2)**3 /
            sqrt(radius**dimension*ball_integral(dimension, 6)))


def temporal_profile(time, halfwidth):
    """Nonnegative C2 pulse on [-halfwidth,halfwidth], normalized in L1."""
    if not isfinite(halfwidth) or halfwidth <= 0:
        raise ValueError('Positive finite halfwidth required')
    return max(0., 1-(time/halfwidth)**2)**3/(halfwidth*ball_integral(1, 3))


def interior_kernel_2(time, distance):
    if distance < 0 or time <= distance:
        raise ValueError('Strict future timelike separation required')
    return time/(2*pi*(time*time-distance*distance)**1.5)


def signal_bounds(protocol):
    """Analytic positive interval; floating values evaluate an exact inequality."""
    protocol.require_timelike()
    a, delta, L, T = (protocol.radius, protocol.pulse_halfwidth,
                      protocol.separation, protocol.delay)
    B2 = spatial_l1_squared(2, a)
    lower = B2*interior_kernel_2(T+2*delta, max(0., L-2*a))
    upper = B2*interior_kernel_2(T-2*delta, L+2*a)
    return dict(initial_exact=0., final_lower=lower, final_upper=upper,
                timelike_margin=protocol.timelike_margin)


def normalized_bessel(order, argument):
    z = abs(float(argument))
    if z < 1e-3:
        x = z*z/4
        return 1-x/(order+1)+x*x/(2*(order+1)*(order+2))
    return gamma(order+1)*(2/z)**order*jv(order, z)


def spatial_transform(momentum, dimension, radius):
    return sqrt(spatial_l1_squared(dimension, radius))*normalized_bessel(
        3+dimension/2, momentum*radius)


def temporal_transform(frequency, halfwidth):
    return normalized_bessel(3.5, frequency*halfwidth)


def fourier_tail_bound(dimension, protocol, cutoff):
    """Rigorous absolute tail bound C_h^2 ||Delta g||_2^2 / cutoff^10.

    C_h = ||h'''||_1 = 273/(8 delta^3); Parseval supplies the spatial
    fourth spectral moment.  This controls truncation, not quad roundoff.
    """
    if dimension not in (2, 3) or not isfinite(cutoff) or cutoff <= 0:
        raise ValueError('d=2 or 3 and positive finite cutoff required')
    laplacian_norm2 = {2: 672/5, 3: 585/2}[dimension]/protocol.radius**4
    temporal_derivative_l1 = 273/(8*protocol.pulse_halfwidth**3)
    return temporal_derivative_l1**2*laplacian_norm2/cutoff**10


def fourier_response(dimension, protocol=Protocol(), cutoff=64.):
    """Independent radial Fourier representation of the smeared amplitude.

    quad_error is an adaptive quadrature estimate, not an interval proof.
    The exact zero/positive certificate is supplied by signal_bounds.
    """
    if dimension not in (2, 3):
        raise ValueError('d=2 or 3 required')
    tail = fourier_tail_bound(dimension, protocol, cutoff)

    def integrand(k):
        g = spatial_transform(k, dimension, protocol.radius)
        h = temporal_transform(k, protocol.pulse_halfwidth)
        angular = j0(k*protocol.separation) if dimension == 2 else np.sinc(k*protocol.separation/pi)
        factor = 1/(2*pi) if dimension == 2 else 1/(2*pi*pi)
        return -factor*k**(dimension-1)*g*g*h*h*angular*cos(k*protocol.delay)

    value, estimate = quad(integrand, 0, cutoff, epsabs=2e-14, epsrel=2e-12, limit=1200)
    return dict(noncompact=dimension, cutoff=cutoff, response=value,
                truncation_bound=tail, quad_error=estimate)


def positive_position_response(protocol=Protocol(), radial_order=12,
                               angular_order=24, temporal_order=12):
    """Positive d=2 position integral, independent of the Fourier formula.

    Gauss-Jacobi nodes integrate the cubic radial/time weights; uniform
    trapezoidal nodes integrate the two angles.  Convergence is numerical;
    signal_bounds is the analytic enclosure of the exact integral.
    """
    protocol.require_timelike()
    if min(radial_order, angular_order, temporal_order) < 2:
        raise ValueError('At least two nodes in every integration direction')
    radial, wr = roots_jacobi(radial_order, 3, 0)
    radius = protocol.radius*np.sqrt((radial+1)/2)
    wr = wr/wr.sum()
    angles = 2*pi*np.arange(angular_order)/angular_order
    points = np.stack((np.outer(radius, np.cos(angles)),
                       np.outer(radius, np.sin(angles))), axis=-1).reshape(-1, 2)
    weights = np.repeat(wr/angular_order, angular_order)
    differences = points[:, None, :]-points[None, :, :]
    differences[:, :, 0] += protocol.separation
    distance2 = np.sum(differences*differences, axis=-1)
    pair_weights = weights[:, None]*weights[None, :]
    times, wt = roots_jacobi(temporal_order, 3, 3)
    wt = wt/wt.sum()
    value = 0.
    for i, ui in enumerate(times):
        for j, uj in enumerate(times):
            time = protocol.delay+protocol.pulse_halfwidth*(uj-ui)
            kernel = time/(2*pi*(time*time-distance2)**1.5)
            value += wt[i]*wt[j]*float(np.sum(pair_weights*kernel))
    return spatial_l1_squared(2, protocol.radius)*value


def robustness_budget(protocol=Protocol(), leakage_source=0., leakage_detector=0.,
                      local_potential_bound=0.):
    """Conditional channel bounds from KK block unitarity and Duhamel.

    Internal zero-mode coefficients have a common calibrated phase.
    local_potential_bound bounds a Hermitian multiplication operator in a
    fixed canonical frame, not arbitrary nonlocal quantum corrections.
    """
    if not (0 <= leakage_source <= 1 and 0 <= leakage_detector <= 1):
        raise ValueError('Leakage norms must be in [0,1]')
    if not isfinite(local_potential_bound) or local_potential_bound < 0:
        raise ValueError('Nonnegative finite local-potential bound required')
    bounds = signal_bounds(protocol)
    zero_coefficient = sqrt(1-leakage_source**2)*sqrt(1-leakage_detector**2)
    leakage = leakage_source*leakage_detector
    perturbation = (protocol.delay+2*protocol.pulse_halfwidth)*local_potential_bound
    initial_upper = leakage+perturbation
    final_lower = zero_coefficient*bounds['final_lower']-leakage-perturbation
    return dict(leakage_source=leakage_source, leakage_detector=leakage_detector,
                local_potential_bound=local_potential_bound, zero_coefficient=zero_coefficient,
                kk_error=leakage, potential_error=perturbation,
                initial_absolute_upper=initial_upper, final_lower=final_lower,
                separation_gap=final_lower-initial_upper)


def diamond_bound(protocol=Protocol(), center_s=0., dilaton_intercept=-80.,
                  length_unit_over_ls=20., absolute_start=0.):
    """Late endpoint diamond: fixed spatial extent at every absolute time.

    center_s, absolute_start and protocol coordinates use one common length
    unit; length_unit_over_ls converts it to string units.
    """
    values = (center_s, dilaton_intercept, length_unit_over_ls, absolute_start)
    if not all(isfinite(x) for x in values) or length_unit_over_ls <= 0:
        raise ValueError('Finite coordinates and positive length-unit ratio required')
    extent = protocol.radius+protocol.delay/2+protocol.pulse_halfwidth
    smax = center_s+extent
    phi_max = dilaton_intercept+smax*length_unit_over_ls/2
    return dict(absolute_start=absolute_start, radius=protocol.radius,
                pulse_halfwidth=protocol.pulse_halfwidth, separation=protocol.separation,
                delay=protocol.delay, center_s=center_s, diamond_s_lower=center_s-extent,
                diamond_s_upper=smax, length_unit_over_ls=length_unit_over_ls,
                dilaton_intercept=dilaton_intercept, phi_max=phi_max,
                coupling_max=exp(phi_max))
