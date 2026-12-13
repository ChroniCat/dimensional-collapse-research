"""M3. Minimally coupled scalar on two flat directions times a varying circle."""

from dataclasses import dataclass
from math import asinh, exp, expm1, fsum, hypot, isfinite, log, log1p, pi, sin, sinh, sqrt, tanh
from cmath import exp as cexp
from numbers import Integral

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Mode:
    """M²=m²+|k|². T scales circle conformal time except on the axis proxy."""
    profile: str
    A: float
    T: float
    M: float
    n: int

    def __post_init__(self):
        if self.profile not in ("pulse", "ramp", "axis"):
            raise ValueError("unknown radius profile")
        if not all(map(isfinite, (self.A, self.T, self.M))) or (
                self.A < 0 or self.T <= 0 or self.M < 0 or exp(-2*self.A) == 0):
            raise ValueError("require A>=0 with resolvable r², T>0 and M>=0")
        if not isinstance(self.n, Integral) or not (self.M or self.n):
            raise ValueError("integer n required, the joint zero mode has no oscillator vacuum")

    @property
    def r(self):
        return exp(-self.A)

    @property
    def out_radius(self):
        return self.r if self.profile == "ramp" else 1.

    def omega(self, R):
        """Frequency with respect to d eta = dt/R. Physical gap is omega/R."""
        return hypot(self.n, self.M*R)

    def background(self, s):
        """Return radius, d log R/ds, d eta/ds with s spanning (-inf, inf)."""
        if self.profile == "axis":
            R = exp(-self.A/(1+s*s))
            return R, 2*self.A*s/(1+s*s)**2, self.T/R
        z = exp(-2*abs(s))
        sech2 = 4*z/(1+z)**2
        r2, delta = exp(-2*self.A), -expm1(-2*self.A)
        if self.profile == "ramp":
            # Avoid cancelling 1 - tanh(s) at late times.
            R2 = r2 + delta*(z if s >= 0 else 1)/(1+z)
            return sqrt(R2), -delta*sech2/(4*R2), self.T
        t = tanh(s)
        R2 = r2 + delta*t*t
        return sqrt(R2), delta*t*sech2/R2, self.T

    def tail_bound(self, S):
        """Absolute truncation bound on asinh(|beta|), excluding solver error."""
        # Compute the changes in R² directly, even when R rounds to unity.
        z = exp(-2*S)
        if self.profile == "axis":
            drop = -expm1(-2*self.A/(1+S*S))
        elif self.profile == "pulse":
            drop = -expm1(-2*self.A)*4*z/(1+z)**2
        else:
            drop = -expm1(-2*self.A)*z/(1+z)
        start = .25*log1p(drop*(self.M/self.omega(self.background(-S)[0]))**2)
        if self.profile == "ramp":
            return start + .25*log1p(drop*(self.M/self.omega(self.r))**2)
        return 2*start


def _log_sinh(x):
    return x + log(-expm1(-2*x)) - log(2.)


def exact_occupation(mode):
    """In/out |beta|², in log space to avoid overflow in the adiabatic limit."""
    if not mode.M or not mode.A:
        return 0.
    a = mode.omega(1.)
    b = mode.omega(mode.out_radius)
    D = mode.M**2 * (-expm1(-2*mode.A))
    p = pi*mode.T
    if mode.profile == "ramp":
        diff = D/(a+b)
        return exp(2*_log_sinh(p*diff/2) - _log_sinh(p*a) - _log_sinh(p*b))
    if mode.profile == "pulse":
        V = mode.T**2*D
        if V <= .25:
            log_num = log(sin(pi*V/(.5 + sqrt(.25-V))))
        else:
            x = pi*sqrt(V-.25)
            log_num = x + log1p(exp(-2*x)) - log(2.)
        return exp(2*(log_num-_log_sinh(p*a)))
    raise ValueError("no closed formula used for the axis proxy")


def ramp_tail(A, T, M, N):
    """Upper bound on sum of |n|>N out particle energies, at one fixed k."""
    if min(A, M, N) < 0 or T <= 0 or not isinstance(N, Integral):
        raise ValueError("require A,M,N>=0, integer N and T>0")
    k = N+1
    u = 2*pi*T
    q, qk = exp(-u), exp(-u*k)
    d = -expm1(-u)
    r = exp(-A)
    return 2*qk*((k+M*r)/d + q/d**2)/(r*(-expm1(-u*k))**2)


def _moment(w, rate):
    """Integral from w to infinity of x² exp(-rate*x) dx."""
    return exp(-rate*w)*(w*w + 2*w/rate + 2/rate**2)/rate


def ramp_area_bounds(A, T, mass=1., N=6):
    """Enclose the out particle energy per transverse area, all n!=0, all k.

    The bounds use exponential moments, with no transverse momentum cutoff.
    See theory/M3.md. Floating-point evaluation is not interval arithmetic.
    """
    if mass < 0 or A < 0 or T <= 0 or not isinstance(N, Integral) or N < 1:
        raise ValueError("require mass,A>=0, T>0 and integer N>=1")
    r, rate = exp(-A), 2*pi*T
    k = N+1
    ratio = exp(-rate)*(1+1/k)**2
    if ratio >= 1:
        raise ValueError("increase N for this short ramp")
    lower, upper = [], []
    for n in range(1, N+1):
        w, v = hypot(n, r*mass), hypot(n, mass)
        weight = -expm1(-rate*w)
        planck = fsum(_moment(w, j*rate) for j in range(1, 5))
        error = 2*r*r*exp(-rate*w/2)*_moment(v, rate/2)/weight
        lower.append(max(0., planck-error))
        upper.append(planck+_moment(w, 5*rate)/weight)
    upper.append(_moment(k, rate)/(-expm1(-rate*k)*(1-ratio)))
    scale = 1/(pi*r**3)
    return scale*fsum(lower), scale*fsum(upper)


def integrate(mode, S=18., rtol=1e-10, *, canonical=False):
    """Integrate from -S to S, returning |beta| and peak Wronskian error.

    canonical=True propagates (field, conjugate momentum) with no derivatives
    of R and projects on the instantaneous positive/negative basis only at S.
    """
    if not isfinite(S) or S <= 0 or not isfinite(rtol) or rtol <= 0:
        raise ValueError("require a finite positive integration window and tolerance")
    if canonical:
        start = mode.omega(mode.background(-S)[0])
        y = np.array([1., -1j*start])/sqrt(2*start)

        def rhs(s, state):
            R, _, scale = mode.background(s)
            field, momentum = state
            return scale*momentum, -scale*mode.omega(R)**2*field
    else:
        y = np.array([1., 0., 0.], dtype=complex)

        def rhs(s, state):
            R, slope, scale = mode.background(s)
            w = mode.omega(R)
            alpha, beta, phase = state
            coupling = .5*(mode.M*R/w)**2*slope*cexp(2j*phase.real)
            return coupling*beta, coupling.conjugate()*alpha, scale*w

    peak = 0.
    for interval in ((-S, 0.), (0., S)):
        sol = solve_ivp(rhs, interval, y, method="DOP853", rtol=rtol,
                        atol=rtol*1e-3, max_step=.25)
        if not sol.success:
            raise RuntimeError(sol.message)
        u, v = sol.y[:2]
        invariant = 2*(u*v.conj()).imag if canonical else abs(u)**2-abs(v)**2
        peak = max(peak, float(np.max(abs(invariant-1))))
        y = sol.y[:, -1]
    if canonical:
        w = mode.omega(mode.background(S)[0])
        return float(abs(w*y[0]-1j*y[1])/sqrt(2*w)), peak
    return float(abs(y[1])), peak


def occupation_interval(beta_abs, bound):
    x = asinh(beta_abs)
    return sinh(max(0., x-bound))**2, sinh(x+bound)**2
