"""A tuned, nonnegative Casimir radion potential with a finite Minkowski minimum.

The coefficients count physical periodic bosonic/fermionic degrees of freedom.
The default b=1.02, f=2 is per copy of N=100 scalar/Majorana pairs, with the
two leading massless graviton degrees of freedom included as 2/N.

Units: z=2*pi*m*R; r(z)=rho_C/m^4 per matter copy. R0=Rstar, u=log(R/Rstar).
V_3=2*pi*Rstar*N*m^4*U(u), M3=2*pi*Rstar*M4^2.
With tau=sqrt(N)*m^2*t_E/M4: h^2=u'^2+U, u''+2*h*u'+U'/2=0.
This is a two-derivative, quasi-static one-loop effective potential, not a
solution for the complete stress tensor in an arbitrary time-dependent state.
"""
from dataclasses import dataclass
from functools import lru_cache
from math import ceil, exp, factorial, isfinite, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import kv, kvp


A = pi*pi/90.
C = 45./pi**4


def kernel(z, cutoff=44.):
    """H,H',H'',J,J',L,L' and the number of retained positive Bessel terms.

    The exponentially small truncation is controlled independently by
    tail_bounds. Floating-point evaluation itself is not interval arithmetic.
    """
    z = float(z)
    if not isfinite(z) or z <= 0:
        raise ValueError('z=2*pi*m*R must be finite and strictly positive')
    if z > 1e50:  # Every Bessel term is below binary64's subnormal range.
        return dict(H=0., H_prime=0., H_second=0., J=0., J_prime=0.,
                    L=0., L_prime=0., terms=12)
    nmax = max(12, int(ceil(cutoff/z)))
    if nmax > 500000:
        raise ValueError('Use a small-z asymptotic analysis below this evaluator range')
    n = np.arange(1, nmax+1, dtype=float)
    k0, k1, k2 = (kv(order, n*z) for order in (0, 1, 2))
    s2, s1, s0, sn1 = np.sum(k2/n**2), np.sum(k1/n), np.sum(k0), np.sum(n*k1)
    H = C*z*z*s2
    Hp = -C*z*z*s1
    Hpp = -C*(z*s1-z*z*s0)
    J = H-z*Hp/4.
    Jp = -C*(2*z*z*s1+z**3*s0)/4.
    L = J-z*Jp/6.
    Lp = -C*(8*z*z*s1+4*z**3*s0+z**4*sn1)/24.
    return dict(H=H, H_prime=Hp, H_second=Hpp, J=J, J_prime=Jp,
                L=L, L_prime=Lp, terms=nmax)


def tail_bounds(z, terms):
    """Analytic bounds on the omitted positive H and J sums.

    K_nu(x) <= exp(-x+nu^2/(2*x))*sqrt(2*pi/x), from its positive
    integral representation and a whole-line Gaussian bound. Remaining
    inverse powers of n are bounded by their first omitted value.
    The displayed doubles are evaluations of the analytic bounds, not
    outward-rounded machine enclosures.
    """
    z, terms = float(z), int(terms)
    if z <= 0 or terms < 1:
        raise ValueError('Positive z and truncation degree required')
    n = terms+1.
    base = sqrt(2*pi/z)*exp(-n*z)/(-np.expm1(-z))
    H = C*z*z*exp(2/(n*z))*base/n**2.5
    J_extra = C*z**3/4*exp(.5/(n*z))*base/n**1.5
    return dict(H=H, J=H+J_extra)


@dataclass(frozen=True)
class CasimirModel:
    bosons: float = 1.02
    fermions: float = 2.
    cutoff: float = 44.

    def __post_init__(self):
        if (not isfinite(self.bosons) or not isfinite(self.fermions)
                or not 0 < self.bosons < self.fermions or self.cutoff < 24):
            raise ValueError('Require finite 0 < bosons < fermions and cutoff >= 24')
        target = self.bosons/self.fermions
        left, right = .1, 4.
        while kernel(left, self.cutoff)['J'] < target:
            left /= 2
        while kernel(right, self.cutoff)['J'] > target:
            right *= 2
        zstar = brentq(lambda z: kernel(z, self.cutoff)['J']-target,
                       left, right, xtol=5e-15, rtol=9e-16)
        object.__setattr__(self, 'z_star', zstar)
        object.__setattr__(self, 'radius_m', zstar/(2*pi))
        r, _, _ = self.density(zstar)
        object.__setattr__(self, 'lambda4', -r)
        object.__setattr__(self, '_taylor', self._make_taylor(12))
        upper = 1.
        while self.potential(upper)[1] > 0:
            upper *= 2
        barrier = brentq(lambda u: self.potential(u)[1], .02, upper,
                         xtol=5e-15, rtol=9e-16)
        object.__setattr__(self, 'barrier_u', barrier)
        object.__setattr__(self, 'barrier_height', self.potential(barrier)[0])
        object.__setattr__(self, 'radion_mass2', self.potential(0.)[2]/2.)

    def density(self, z):
        """rho_C/m^4 and its first two derivatives with respect to z."""
        z = float(z)
        k = kernel(z, self.cutoff)
        inverse = 1/z
        r = A*(self.fermions*k['H']-self.bosons)*inverse**4
        r1 = 4*A*(self.bosons-self.fermions*k['J'])*inverse**5
        r2 = 4*A*(-5*(self.bosons-self.fermions*k['J'])*inverse**6
                   -self.fermions*k['J_prime']*inverse**5)
        return r, r1, r2

    def _make_taylor(self, degree):
        """Avoid subtractive cancellation of U~u^2 near its minimum.

        q(u)=r(zstar*exp(u))-r(zstar), q(0)=q'(0)=0 analytically.
        All k>=2 derivatives use Bessel derivative identities. The numeric
        zstar differs from the defining root at floating precision.
        """
        z = self.z_star
        n = np.arange(1, kernel(z, self.cutoff)['terms']+1, dtype=float)
        y = n*z
        operator = np.array([1.])
        q = np.zeros(degree+1)
        for k in range(degree+1):
            if k >= 2:
                transformed = sum(co*y**j*kvp(2, y, j)
                                  for j, co in enumerate(operator) if co)
                derivative = (self.fermions/(2*pi*pi*z*z)*np.sum(transformed/n**2)
                              -self.bosons*A/z**4*(-4.)**k)
                q[k] = derivative/factorial(k)
            following = np.zeros(len(operator)+1)
            for j, co in enumerate(operator):
                following[j] += (j-2)*co
                following[j+1] += co
            operator = following
        out = np.zeros(degree+1)
        for k in range(2, degree+1):
            out[k] = sum(q[j]*(-2.)**(k-j)/factorial(k-j) for j in range(2, k+1))
        jp = kernel(z, self.cutoff)['J_prime']
        out[2] = -2*A*self.fermions*jp/z**3
        return out

    def potential(self, u):
        """Return U, dU/du, d2U/du2 in the normalization documented above."""
        u = float(u)
        if not isfinite(u) or not -9. < u < 200.:
            raise ValueError('Evaluator requires finite -9 < log(R/Rstar) < 200')
        if abs(u) < .02:
            c = self._taylor
            k = np.arange(2, len(c))
            U = u*u*np.polynomial.polynomial.polyval(u, c[2:])
            U1 = u*np.polynomial.polynomial.polyval(u, k*c[2:])
            U2 = np.polynomial.polynomial.polyval(u, k*(k-1)*c[2:])
            return float(U), float(U1), float(U2)
        z = self.z_star*exp(u)
        r, r1, r2 = self.density(z)
        q = self.lambda4+r
        factor = exp(-2*u)
        return (factor*q, factor*(-2*q+z*r1),
                factor*(4*q-3*z*r1+z*z*r2))

    def vacuum(self):
        return dict(bosons=self.bosons, fermions=self.fermions, z_star=self.z_star,
                    radius_m=self.radius_m, lambda4_over_m4=self.lambda4,
                    U_second=self.potential(0.)[2], radion_mass2_coefficient=self.radion_mass2,
                    kk_gap_over_m=1/self.radius_m, barrier_u=self.barrier_u,
                    barrier_radius_ratio=exp(self.barrier_u),
                    barrier_height=self.barrier_height)

    def adiabatic(self, u, velocity, hubble, mass_over_planck=1e-12, copies=100):
        """Dimensionless 4D rate*radius for a 3D-Einstein-frame trajectory."""
        factor = sqrt(copies)*mass_over_planck*self.radius_m*exp(2*float(u))
        return dict(radial_rate_radius=factor*abs(velocity),
                    planar_rate_radius=factor*abs(hubble-velocity))


@lru_cache(maxsize=1)
def default_model():
    return CasimirModel()


def potential(u):
    return default_model().potential(u)


def vacuum():
    return default_model().vacuum()
