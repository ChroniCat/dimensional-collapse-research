"""Local zeta stress on the regular axis from the original 4D scattering spectrum.

Only axis values are returned. The field is massless, with curvature coupling
0 <= xi <= 1/6; xi=0 is the original minimal probe. The state is continued from
the Euclidean Friedrichs inverse. Units have external curvature length one.
No quantum backreaction is included. Finite curvature counterterms are not
added beyond the zeta prescription at the specified scale mu.
"""
from functools import lru_cache
from math import ceil, isfinite, log, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import loggamma


def coefficients(coupling=0.):
    """Local heat coefficients: K=(a0+a1*t+a2*t²+...)/(16*pi²*t²).

    Each derivative kernel D_i=(1/2+c1_i*t+c2_i*t²+...)/(16*pi²*t³).
    A denotes one sphere/de Sitter direction, B one transverse direction.
    """
    x = float(coupling)
    if not isfinite(x) or not 0 <= x <= 1/6:
        raise ValueError('Use a massless field with 0 <= curvature coupling <= 1/6')
    return dict(coupling=x, a0=1., a1=2*x-1/3, a2=2*x*x+2*x-13/45,
                c0=.5, c1A=x, c1B=x-1/6,
                c2A=x*x+4*x/3-1/6, c2B=x*x+7*x/3-1/2)


def jost_norm(k, l, j=0, coupling=0.):
    """Squared coefficient of rho^|j| in a delta(k-k') normalized radial mode."""
    coefficients(coupling)
    if k <= 0 or not isinstance(l, int) or l < 0 or not isinstance(j, int):
        raise ValueError('Use k>0 and integer l>=0, j')
    a, v = abs(j), sqrt(l*(l+1)+4*coupling)
    logC = (loggamma(a+1.)+loggamma(-1j*k)
            -loggamma((a+1-1j*(k+v))/2)
            -loggamma((a+1-1j*(k-v))/2))
    return float(np.exp(-2*logC.real)/(2*pi))


def densities(k, l, coupling=0.):
    """Return N_0² and 4*N_1² for broadcastable arrays of k and l.

    Long doubles keep the later heat subtraction accurate. The apparent pole
    at k²=l(l+1)+4*xi in the second expression is removable.
    """
    coefficients(coupling)
    k, l = np.asarray(k, dtype=np.longdouble), np.asarray(l, dtype=np.longdouble)
    if np.any(k < 0) or np.any(l < 0):
        raise ValueError('Nonnegative continuous momentum and angular index required')
    v = np.sqrt(l*(l+1)+4*coupling)
    K, V = pi*k, pi*v
    fermi = 1/(1+np.exp(V-K))-1/(1+np.exp(V+K))
    d = k-v
    z = pi*d/2
    small = abs(z) < 1e-5
    safe = np.where(small, 1., z)
    ratio = np.where(small, 1-z*z/6+7*z**4/360, z/np.sinh(safe))
    # (k-v)/sinh(pi*(k-v)/2), including the removable zero.
    ratio *= 2/pi
    numerator, denominator = np.broadcast_arrays(k*(k+v)*np.sinh(K), 2*np.sinh((K+V)/2))
    second = np.divide(numerator, denominator, out=np.zeros_like(numerator),
                       where=denominator != 0)*ratio
    return k*fermi, second


@lru_cache(maxsize=16)
def _gauss(order):
    return leggauss(order)


def heat(t, coupling=0., order=24, tail=64., integrated=False):
    """Axis diagonal kernel and two gradient kernels, or their integrals t..infty.

    The continuous momentum integral uses composite Gauss quadrature, with
    panels no wider than one. k_max²*t=tail, and l_max exceeds k_max by 18.
    The integrated option inserts 1/(k²+1+j²-6*xi), avoiding an outer time
    quadrature. Its returned quantities are regulated, not renormalized.
    """
    coefficients(coupling)
    if not isfinite(t) or t <= 0 or not isinstance(order, int) or order < 8 or not 32 <= tail <= 80:
        raise ValueError('Positive heat time, Gauss order >=8, and 32<=tail<=80 required')
    if t < .0005:
        raise ValueError('Use t>=.0005; smaller cutoffs need a separate precision study')
    top = max(1., sqrt(tail/t))
    panels = ceil(top)
    z, w = _gauss(order)
    k = ((np.arange(panels)[:, None]+(z+1)/2)*top/panels).ravel().astype(np.longdouble)
    weights = np.tile(w, panels).astype(np.longdouble)*top/panels/2
    l = np.arange(ceil(top)+18, dtype=np.longdouble)
    n0, n1 = densities(k[None, :], l[:, None], coupling)
    count = (2*l+1)[:, None]
    s0 = np.sum(count*n0, axis=0, dtype=np.longdouble)
    sa = np.sum(count*l[:, None]*(l[:, None]+1)*n0, axis=0, dtype=np.longdouble)
    sb = np.sum(count*n1, axis=0, dtype=np.longdouble)
    common = weights*np.exp(-t*k*k)
    gap = 1-6*coupling
    den0 = k*k+gap if integrated else 1.
    den1 = k*k+gap+1 if integrated else 1.
    return np.array([2*np.exp(-gap*t)*np.sum(common*s0/den0),
                     np.exp(-gap*t)*np.sum(common*sa/den0),
                     np.exp(-(gap+1)*t)*np.sum(common*sb/den1)],
                    dtype=np.longdouble)/(16*pi*pi)


def subtracted(cutoff, coupling=0., order=24, tail=64.):
    """Finite-cutoff approximants to FP zeta(1), FP D_A(1), FP D_B(1).

    Exact local power/log subtractions and the Euler constant terms specify
    the zeta finite part at mu=1. The remaining error is O(cutoff).
    """
    c = coefficients(coupling)
    values = heat(cutoff, coupling, order, tail, integrated=True)
    t = np.longdouble(cutoff)
    counter = np.array([1/t-c['a1']*np.log(t)-np.euler_gamma*c['a1'],
                        .25/t**2+c['c1A']/t-c['c2A']*np.log(t)-np.euler_gamma*c['c2A'],
                        .25/t**2+c['c1B']/t-c['c2B']*np.log(t)-np.euler_gamma*c['c2B']],
                       dtype=np.longdouble)/(16*pi*pi)
    return np.asarray(values-counter, dtype=float)


# The six controls vary cutoff window, extrapolation degree, quadrature and tail.
CONFIGURATIONS = (
    (.002, .014, 13, 4, 24, 64.),
    (.0015, .0105, 13, 4, 28, 64.),
    (.003, .021, 13, 4, 24, 64.),
    (.002, .014, 13, 5, 24, 64.),
    (.002, .014, 13, 4, 16, 64.),
    (.002, .014, 13, 4, 24, 48.),
)


@lru_cache(maxsize=32)
def samples(coupling=0., configuration=0):
    if not isinstance(configuration, int) or not 0 <= configuration < len(CONFIGURATIONS):
        raise ValueError('Unknown numerical control configuration')
    lower, upper, count, degree, order, tail = CONFIGURATIONS[configuration]
    times = np.linspace(lower, upper, count)
    values = np.array([subtracted(t, coupling, order, tail) for t in times])
    return times, values


@lru_cache(maxsize=32)
def finite_parts(coupling=0., configuration=0):
    """Cutoff extrapolation, with numerical controls rather than interval certification."""
    times, values = samples(coupling, configuration)
    lower, upper, count, degree, order, tail = CONFIGURATIONS[configuration]
    poly = np.polynomial.polynomial.polyfit(times/upper, values, degree)
    fitted = np.polynomial.polynomial.polyval(times/upper, poly).T
    return dict(coupling=coupling, configuration=configuration, lower=lower,
                upper=upper, count=count, degree=degree, order=order, tail=tail,
                wick=poly[0, 0], DA=poly[0, 1], DB=poly[0, 2],
                fit_residual=float(np.max(abs(values-fitted))))


def stress(coupling=0., mu=1., configuration=0, ri=.9):
    """Full axis stress in the static and common freely falling frames."""
    c = coefficients(coupling)
    if not isfinite(mu) or mu <= 0 or not 0 < ri < 1:
        raise ValueError('Require mu>0 and 0<release radius<1')
    x, den = coupling, 16*pi*pi
    part = finite_parts(coupling, configuration)
    shift = 2*log(mu)/den
    F, DA, DB = (part[key]+shift*c[residue] for key, residue in
                 (('wick', 'a1'), ('DA', 'c2A'), ('DB', 'c2B')))
    F0 = c['a2']/den
    lap = 4*(DA+DB-x*F)-2*F0
    A = DA+(x-.25)*lap-x*F
    B = DB+(x/2-.25)*lap
    gamma2 = 1/(1-ri*ri)
    extra = (gamma2-1)*(B-A)
    return dict(coupling=x, mu=mu, wick=F, DA=DA, DB=DB, lap_wick=lap,
                local_zeta0=F0, energy=-A, azimuthal=A, radial=B, circle=B,
                trace=2*(A+B), gamma=sqrt(gamma2), fall_energy=-A+extra,
                fall_radial=B+extra,
                flux_magnitude=sqrt(gamma2*(gamma2-1))*abs(B-A))
