"""Self-gravitating 2+1 tension ring and separate smooth-radion diagnostics."""

from dataclasses import dataclass
from math import expm1, isfinite, log, sqrt

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Ring:
    sigma: float
    L: float = 0.
    delta: float = 1.
    kappa: float = 1.

    def __post_init__(self):
        if (not all(map(isfinite, (self.sigma, self.delta, self.kappa, self.L)))
                or min(self.sigma, self.delta, self.kappa) <= 0 or self.L < 0):
            raise ValueError("require positive tension, gap and coupling, and L >= 0")

    @property
    def s(self):
        return self.kappa * self.sigma

    @property
    def h(self):
        return (self.delta / self.sigma - self.s) / 2

    @property
    def c(self):
        return self.kappa * self.L

    @property
    def lam(self):
        return self.h**2 - self.c

    @property
    def critical(self):
        if self.h <= sqrt(self.c):
            return None
        k = sqrt(self.lam)
        return 1 / sqrt(2*k*(self.h + self.s + k))

    def rest(self, radius):
        """Return exterior mass parameter and initial acceleration on the ++ branch."""
        r = radius
        if not isfinite(r) or r <= 0:
            raise ValueError("require finite, positive radius")
        minus = sqrt(1 + (self.c + self.kappa*self.delta)*r*r)
        # Rationalized form of b = r * (minus - (h+s)*r).
        num = 1 - self.lam*r*r
        if num < -32*np.finfo(float).eps or minus <= self.s*r:
            raise ValueError("negative mass or wrong exterior normal")
        b = r * max(num, 0.) / (minus + (self.h+self.s)*r)
        mu = 2*self.s*b
        if mu >= 1:
            raise ValueError("exterior outside 0 <= mu < 1")
        return mu, self.lam*r - b*b/r**3

    def factors(self, r, v, mu):
        plus = np.sqrt(1 - mu + self.c*r**2 + v**2)
        gap = mu + self.kappa*self.delta*r**2
        minus = np.sqrt(1 + (self.c+self.kappa*self.delta)*r**2 + v**2)
        return minus, plus, gap / (minus + plus)

    def evolve(self, radius, duration, rtol=1.e-11):
        """Integrate the temporal Israel equation. Stop at a half or double radius."""
        mu, _ = self.rest(radius)

        def rhs(t, state):
            r, v = state
            minus, plus, diff = self.factors(r, v, mu)
            acc = plus*(self.kappa*self.delta*r - self.s*minus)/diff - self.c*r
            return v, acc

        def stop(t, state):
            return min(state[0] - radius/2, 2*radius - state[0])

        stop.terminal = True
        sol = solve_ivp(rhs, (0, duration), (radius, 0.), method="DOP853",
                        events=stop, rtol=rtol, atol=rtol*.01*np.array([radius, 1.]),
                        dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol

    def radius_squared(self, r0, t):
        """Closed form up to the first singularity or branch boundary."""
        _, acc = self.rest(r0)
        k = sqrt(abs(self.lam))
        if self.lam == 0:
            sn = t
        else:
            sn = (np.sinh if self.lam > 0 else np.sin)(k*t) / k
        return r0**2 + r0*acc*sn**2


@dataclass(frozen=True)
class Wells:
    """V(u) = base(-u/a) - L. sigma0 and width are degenerate flat-wall estimates."""
    a: float
    B: float
    delta: float = 1.
    kappa: float = 1.

    def __post_init__(self):
        if (not all(map(isfinite, (self.a, self.B, self.delta, self.kappa)))
                or min(self.a, self.delta, self.kappa) <= 0 or self.B <= 3*self.delta):
            raise ValueError("two nondegenerate minima require a > 0 and B > 3*delta > 0")

    @property
    def base(self):
        z = Polynomial([0., 1.])
        return self.B*z**2*(1-z)**2 - self.delta*z**2*(3-2*z)

    @property
    def top(self):
        return (1-3*self.delta/self.B)/2

    @property
    def sigma0(self):
        return self.a*sqrt(self.B/self.kappa)/3

    @property
    def width(self):
        return 2*log(9)*self.a / sqrt(self.kappa*self.B)

    @property
    def endpoint_bound(self):
        return self.delta / expm1(2*self.a)

    def nec_bound(self):
        """Supremum of V_base + V_base,u/2, including both endpoints."""
        p = self.base
        q = p - p.deriv()/(2*self.a)
        z = [0., 1.] + [float(x.real) for x in q.deriv().roots()
                         if abs(x.imag) < 1.e-12 and 0 < x.real < 1]
        return max((float(q(x)), x) for x in z)

    def winding_speed_sq(self, L):
        """Squared compact-direction speed at the stationary barrier for -P(X)."""
        p = self.base
        v = p(self.top) - L
        if v >= 0:
            raise ValueError("nonpositive kinetic coefficient at the barrier")
        return -p.deriv(2)(self.top)/(2*v*self.a**2) - 3
