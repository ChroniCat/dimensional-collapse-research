"""Exterior vector modes of the sourced walls, including nonzero circle harmonics."""
import unittest
from fractions import Fraction as Q
from math import exp, sqrt

import numpy as np
from scipy.integrate import quad
from solver.normal import field, geo, CIRCLE, potential
from validation.normal_proof import I


def signs(c, X, v, f, unit):
    return squared_signs(c*c, X, v, f, unit)


def squared_signs(c2, X, v, f, unit):
    """Lower bound B and the square remainder on the exterior branch."""
    y, n = 1-X, (1+7*v)/2
    g = 1-n*y/4+7*v*(1-v)*y/(4*n)+X/2
    U = unit+f*(1-n*y/4)
    D = (15*(unit+f)-3*n*y*f)/4
    C = c2*n*f*(unit+y*f)
    return U, U*U-C*g*g, D, D*D-C*(4*g+1)**2


def certify(family=False):
    """Check 1<=x<=100 by subdivision. In the tail divide the tests by f or f²."""
    c = Q(1, 2) if family else Q(9, 10)
    delta2 = I(0, Q(1, 10**16)) if family else I(Q(1, 10**8))
    todo, count = [I(1, 100 if family else 101)], 0
    while todo:
        x = todo.pop()
        f = Q(3, 5)*(x**4-1)**2/x**7
        tests = signs(c, delta2*(x**4-1), 1/x**4, f, I(1))
        if min(t.lo for t in tests) > 0:
            count += 1
            continue
        if x.hi-x.lo < Q(1, 10**7):
            raise ArithmeticError((float(x.lo), [float(t.lo) for t in tests]))
        mid = (x.lo+x.hi)/2
        todo.extend([I(x.lo, mid), I(mid, x.hi)])
    if family:
        for j in range(64):
            tests = signs(c, I(Q(j, 64), Q(j+1, 64)), I(0, Q(1, 10**8)),
                          I(1), I(0, Q(1, 59)))
            if min(t.lo for t in tests) <= 0:
                raise ArithmeticError(j)
            count += 1
    return count


def background(q):
    b = exp(q)
    z = 1/sqrt(1+b*b)
    y, n, f, T, _, _ = geo(z)
    J = sqrt(T/y)
    u = CIRCLE*field(z)
    r = exp(u)
    up = CIRCLE*sqrt(y*n*f)/2
    Z = r**4
    B = Z*potential(z)[3]
    rem = (15*(1+f)-3*n*y*f)/4 - CIRCLE*(2*potential(z)[1]+sqrt(n*f*T))
    return b, r, J, up, B, rem


class Vector(unittest.TestCase):
    def test_continuous_bounds(self):
        self.assertGreater(certify(), 0)
        self.assertGreater(certify(True), 0)

    def test_double_completion(self):
        # An independent integral in log b. Primes denote d/ds.
        def integrand(q, rhs):
            b, r, J, up, B, rem = background(q)
            t, tp = ((q+2)*(3-q))**2, J*2*(q+2)*(3-q)*(1-2*q)
            m = r**4/b**2
            if rhs:
                return (2.25*m*t*t+r**4*((tp-J*t/2)**2+rem*t*t))/J
            jp = m*(tp+(4*up-2*J)*t)
            return (b/r)**4*jp**2/J
        left, right = [quad(integrand, -2, 3, args=(side,), epsrel=2e-11)[0]
                       for side in (False, True)]
        self.assertAlmostEqual(left/right, 1, places=10)

    def test_curl_reconstruction(self):
        # Solve the master equation for P'' at a point, reconstruct H, then
        # finite difference the reconstructed vector to check both constraints.
        for q in (-3., 0., 3., 9.):
            b, r, J, up, B, rem = background(q)
            m, L = r**4/b**2, b/r
            for k in (0, 1, 8, 32):
                mu = 3.5+k*k
                p, dp = .8+.3j, (.2-.3j)*J/(1 if k else 1+b*b)
                ddp = (k*k/b**2-mu/L**4)*p/m - (4*up-2*J)*dp
                def lifted(t):
                    x = q+t*J
                    b1, r1, *_ = background(x)
                    p1, dp1 = p+t*dp+t*t*ddp/2, dp+t*ddp
                    hs = 1j*k*p1/(mu*b1*b1)
                    hx = -r1**4*dp1/(mu*b1**2)
                    return np.array([hs, hx, b1*b1*hs])
                dt = 2e-4/J
                hs, hx, _ = lifted(0.)
                _, dhx, dflux = (lifted(-2*dt)-8*lifted(-dt)+8*lifted(dt)-lifted(2*dt))/(12*dt)
                curl = dhx-1j*k*hs
                self.assertLess(abs(curl-p/L**4), 2e-8*(abs(dhx)+abs(k*hs)))
                self.assertLessEqual(abs(dflux+1j*k*hx/m), 2e-8*abs(dflux))


if __name__ == '__main__':
    print('Exterior vector intervals', certify(), certify(True))
    unittest.main()
