"""Operational dimension and scale controls for a slowly varying circle.

The heat kernel is exact on each spatial slice R^2 x S^1(R).  The propagator
formulas are exact on the stationary flat product; using them on an evolving
background additionally requires a local adiabatic approximation.  No
function in this module changes the manifold's local dimension.
"""
from math import exp, expm1, floor, isfinite, log, log1p, pi, sqrt, tanh


def _positive(value, name):
    value = float(value)
    if not isfinite(value) or value <= 0:
        raise ValueError(name + " must be finite and positive")
    return value


def _rapid_sums(alpha):
    """Positive-n theta sums, used only with alpha >= pi.

    The analytic omitted-series estimates do not include binary64 rounding.
    Poisson duality keeps this evaluation short at either physical scale.
    """
    if alpha < pi:
        raise ValueError("The rapid representation requires alpha >= pi")
    plain = weighted = 0.
    for n in range(1, 65):
        term = exp(-alpha*n*n)
        plain += term
        weighted += n*n*term
        first = n+1
        lead = exp(-alpha*first*first)
        ratio = exp(-alpha*(2*first+1))
        den = 1-ratio
        tail_plain = lead/den
        tail_weighted = lead*(first*first/den + 2*first*ratio/den**2
                              + ratio*(1+ratio)/den**3)
        if max(tail_plain, tail_weighted) <= 2e-17:
            return plain, weighted, tail_plain, tail_weighted
    raise ArithmeticError("Theta sum did not reach its analytic tail target")


def heat_bounds(alpha):
    """Analytic zero-mode and dimension-error upper-bound expressions.

    For a radius envelope these expressions decrease with alpha >= 1.
    The logarithms retain a nonzero theoretical bound when exp underflows;
    the returned floats are numerical evaluations, not interval enclosures.
    """
    alpha = _positive(alpha, "alpha")
    q3 = exp(-3*alpha)
    den = -expm1(-3*alpha)
    log_heat = log(2)-alpha-log(den)
    log_dimension = log(4)+log(alpha)-alpha+log1p(q3)-3*log(den)
    return dict(heat_relative_bound=exp(log_heat),
                dimension_excess_bound=exp(log_dimension),
                log10_heat_relative_bound=log_heat/log(10),
                log10_dimension_excess_bound=log_dimension/log(10))


def heat_observables(radius, diffusion_time):
    """Diagonal spatial heat kernel and its scale-dependent spectral dimension."""
    radius = _positive(radius, "radius")
    diffusion_time = _positive(diffusion_time, "diffusion_time")
    alpha = diffusion_time/radius**2
    if not isfinite(alpha) or alpha <= 0:
        raise ValueError("diffusion_time / radius^2 must remain finite and positive")
    if alpha >= pi:
        plain, weighted, tail0, tail2 = _rapid_sums(alpha)
        log_theta = log1p(2*plain)
        excess = 4*alpha*weighted/(1+2*plain)
        deficit = 1-excess
        dimension = 2+excess
        representation = 1
    else:
        dual = pi*pi/alpha
        plain, weighted, tail0, tail2 = _rapid_sums(dual)
        log_theta = .5*(log(pi)-log(alpha))+log1p(2*plain)
        deficit = 4*dual*weighted/(1+2*plain)
        excess = 1-deficit
        dimension = 3-deficit
        representation = 0
    log_density = -log(4*pi*diffusion_time)-log(2*pi*radius)+log_theta
    return dict(alpha=alpha, theta=exp(log_theta), log_theta=log_theta,
                heat_kernel=exp(log_density), log_heat_kernel=log_density,
                spectral_dimension=dimension, excess_over_two=excess,
                deficit_below_three=deficit,
                zero_mode_relative_error=expm1(log_theta),
                theta_representation=representation,
                representation_tail_plain=tail0,
                representation_tail_weighted=tail2,
                **heat_bounds(alpha))


def radius_envelope(maximum_radius, diffusion_time):
    """Uniform future heat bounds whenever R(t) <= maximum_radius.

    Requiring alpha_min >= 1 makes monotonicity of the analytic envelopes
    explicit; it does not assume monotonicity of the actual radius history.
    """
    maximum_radius = _positive(maximum_radius, "maximum_radius")
    diffusion_time = _positive(diffusion_time, "diffusion_time")
    alpha_min = diffusion_time/maximum_radius**2
    if alpha_min < 1:
        raise ValueError("The uniform decreasing envelope requires alpha_min >= 1")
    return dict(alpha_min=alpha_min, **heat_bounds(alpha_min))


def position_green_excess(distance_over_radius):
    """Relative massive-mode contribution to the Euclidean 3D zero-mode kernel.

    This is the exact worst angular-separation bound; equality holds for
    coincident circle coordinates.  It refers to a spacetime propagator,
    not the two-dimensional spatial static Poisson Green function.
    """
    x = _positive(distance_over_radius, "distance_over_radius")
    return 2*exp(-x)/(-expm1(-x))


def momentum_green_excess(momentum_times_radius):
    """pi*x*coth(pi*x)-1, with a stable small-x evaluation."""
    x = float(momentum_times_radius)
    if not isfinite(x) or x < 0:
        raise ValueError("momentum_times_radius must be finite and nonnegative")
    y = pi*x
    if y < 1e-3:
        y2 = y*y
        return y2*(1/3+y2*(-1/45+y2*(2/945-y2/4725)))
    return y/tanh(y)-1


def instantaneous_observables(radius_m, energy_m):
    """Dimensionless snapshot at probe length 1/E, with m as reference unit."""
    radius_m = _positive(radius_m, "radius_m")
    energy_m = _positive(energy_m, "energy_m")
    er = energy_m*radius_m
    heat = heat_observables(radius_m, 1/energy_m**2)
    return dict(radius_m=radius_m, energy_m=energy_m,
                energy_times_radius=er, kk_gap_m=1/radius_m,
                kk_modes_below_or_at_energy=1+2*floor(er),
                position_green_relative_error=position_green_excess(1/er),
                momentum_green_relative_error=momentum_green_excess(er),
                momentum_green_bound=pi*pi*er*er/3, **heat)


def lift_controls(u, velocity, hubble, potential_derivative, epsilon_g, mradius_star):
    """Four-dimensional Hubble/curvature controls for an on-shell radion path.

    u'=velocity, h'= -2 velocity^2,
    velocity'= -2 h velocity - U'(u)/2, with prime d/dtau.
    epsilon_g = sqrt(N)*m/M4, mradius_star = m*Rstar.
    The coefficients use the 4D proper-time lapse, not Einstein-frame time.
    """
    u, velocity, hubble, potential_derivative = map(
        float, (u, velocity, hubble, potential_derivative))
    if not all(isfinite(x) for x in (u, velocity, hubble, potential_derivative)):
        raise ValueError("Path data must be finite")
    if hubble < 0:
        raise ValueError("The capture theorem uses the expanding branch")
    epsilon_g = _positive(epsilon_g, "epsilon_g")
    mradius_star = _positive(mradius_star, "mradius_star")
    A = hubble-velocity
    radial_acc = hubble*hubble+hubble*velocity-2*velocity*velocity+potential_derivative/2
    circle_acc = 2*velocity*velocity-2*hubble*velocity-potential_derivative/2
    scale = epsilon_g*mradius_star*exp(2*u)
    mass_scale = epsilon_g*exp(u)
    sectional = (radial_acc, circle_acc, A*A, velocity*A)
    return dict(hubble_radius_xy=scale*A,
                hubble_radius_circle=scale*velocity,
                hubble_mass_xy=mass_scale*A,
                hubble_mass_circle=mass_scale*velocity,
                curvature_radius_squared=scale*scale*max(map(abs, sectional)),
                kretschmann_radius_fourth=4*scale**4*(
                    2*radial_acc**2+circle_acc**2+A**4+2*velocity**2*A**2),
                lapse_dt4_dtau_over_inverse_kappa=exp(-u))
