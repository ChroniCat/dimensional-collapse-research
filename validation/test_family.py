"""Uniform straight-wall certificates for C=1/2 and 0<delta<=1e-8."""
from fractions import Fraction as Q
from math import exp, expm1, inf, isqrt, log, sqrt
import unittest

from scipy.integrate import quad

from validation.normal_proof import I, bounds, proof, scaled_bounds


def family_proof():
    c = Q(1, 2)
    nodes = [I(1, 100)]
    accepted = 0
    while nodes:
        x = nodes.pop()
        tests = bounds(x, c, I(0, Q(1, 10**16)))[0]
        if all(v.lo > 0 for v in tests):
            accepted += 1
            continue
        if x.hi-x.lo < Q(1, 10**9):
            raise ArithmeticError((x.lo, x.hi, [float(v.lo) for v in tests]))
        mid = (x.lo+x.hi)/2
        nodes.extend((I(x.lo, mid), I(mid, x.hi)))
    # At x>=100 divide by f or f². The tangent sector is treated by
    # the factored identity in theory/M4-family.md at this end.
    w = I(0, Q(1, 10**8))
    v = I(0, Q(1, 59))
    pieces = 128
    for j in range(pieces):
        zz = I(Q(51*j, 50*pieces), Q(51*(j+1), 50*pieces))
        tests = scaled_bounds(c, zz, w, I(1), v)[0]
        if not all(t.lo > 0 for t in tests[:-1]):
            raise ArithmeticError((j, [float(t.lo) for t in tests]))
    # z²=1.02 implies x>=100, f>=59, so T<0.
    scale, total, k = 10**10, Q(0), 256
    for octave in range(14):
        lo, hi = 2**octave, min(2**(octave+1), 10000)
        for i in range(k):
            b = lo+Q((i+1)*(hi-lo), k)
            f = Q(3, 5)*(b**4-1)**2/b**7
            n = (1+7/b**4)/2
            value = Q(3, 5)*n/(b*(1+f))
            total += Q(hi-lo, k)*isqrt(value*scale**2//1)/scale
    return accepted, pieces, total*c


GAMMA = .5/sqrt(2.)


def offset():
    """Asymptotic constant, with the subtraction rationalized at infinity."""
    def core(t):
        a = exp(-t)
        p, q = 1+7*a**4, (1-a**4)**2+5*a/3
        return GAMMA*(9*a**4-a**8-5*a/3)/(sqrt(q)*(sqrt(p)+sqrt(q)))
    return quad(core, 0., inf, epsabs=1e-14, epsrel=1e-13)[0]+GAMMA*log(2)/2


def log_observables(t):
    """At t=log(x_e), return log(contrast) and the core Ricci eigenvalue modulus."""
    def kernel(u):
        s = t-u*u
        y = expm1(-4*u*u)/expm1(-4*t)
        return 2*u*GAMMA*sqrt((1+7*exp(-4*s))/(y*expm1(-4*s)**2+5*exp(-s)/3))
    # Resolve the u=O(exp(-t/2)) layer and its tail with a graded mesh.
    cuts = [exp(-t/2)]
    while cuts[-1] < .25:
        cuts.append(4*cuts[-1])
    cuts += [1., sqrt(t-1)]
    L = quad(kernel, 0., sqrt(t), points=cuts, epsabs=1e-13,
             epsrel=1e-13, limit=300)[0]
    f = .6*exp(t)*expm1(-4*t)**2
    n = .5+3.5*exp(-4*t)
    A = exp(-2*L)*(2+2*f-.75*sqrt(n*f))
    return L, A


def tangent_identity(X, v, f):
    """Return three rational forms of X*D_h at a nonzero interior point."""
    y, n = 1-X, (1+7*v)/2
    T = 1+y*f
    h = 3*X/2-y*v
    minus_dh = 3*y*X+2*y*v*(1-y*v)
    nq = 7*y*v*(1-v)
    lp = y*(1+f-n*y*f/2)/T-1-2*X-nq/n+n*y
    direct = T*(minus_dh-h*h-lp*h)-9*X/4
    p0 = v*(10+61*X+(16-191*X)*v+70*(1-X)*v**2)/(4*(1+7*v))
    p1 = (X*(21-15*X)+v*(18+282*X-258*X*X)
          +v*v*(151*X*X-155*X+4)+42*v**3*(1-X)**2)/(8*(1+7*v))
    term = scaled_bounds(Q(1, 2), I(X), I(v), I(f), I(1))[0][-1]
    if term.lo != term.hi:
        raise ArithmeticError("non-singleton interval at an exact point")
    return direct, y*(p0+f*p1), term.lo if y > Q(1, 4) else y*term.lo


class Family(unittest.TestCase):
    def test_tangent_identity(self):
        # After clearing 1+7v, each difference has degrees <=(4,4,1).
        # Six grid values per nontrivial variable and two in f suffice.
        for i in range(1, 7):
            for j in range(1, 7):
                for f in (Q(0), Q(3, 2)):
                    direct, factored, interval = tangent_identity(Q(i, 7), Q(j, 7), f)
                    self.assertEqual(direct, factored)
                    self.assertEqual(interval, direct)

    def test_asymptotic_law(self):
        C = offset()
        self.assertAlmostEqual(C, .113890234560016, places=12)
        k = GAMMA*sqrt(5/3)/2
        for exponent in (4, 6, 8, 10, 12):
            t = log(10)*exponent
            L, A = log_observables(t)
            if exponent == 4:
                self.assertAlmostEqual(L, 3.367981948269, places=10)
            error = L-GAMMA*t-C
            ratio = A/(1.2*exp((1/GAMMA-2)*L-C/GAMMA))
            self.assertLess(abs(error*exp(t/2)+k), .4*exp(-t/2))
            self.assertLess(abs(ratio-1), .4*exp(-t/2))
            self.assertLess(abs((ratio-1)*exp(t/2)-(k/GAMMA-.625*sqrt(.3))),
                            1.1*exp(-t/2))


    def test_uniform(self):
        count, pieces, lower = family_proof()
        self.assertGreater(count+pieces, 0)
        self.assertGreater(lower, 3)

    def test_second(self):
        count, lower = proof(second=True)
        def speed(x):
            z2 = (x**4-1)*1e-16
            f = .6*(x**4-1)**2/x**7
            n = .5+3.5/x**4
            return .5*sqrt(.6*n/(x*(1+(1-z2)*f)))
        radius = (1+1e16)**.25
        integral = quad(speed, 1, radius, points=[2., 10., 100., 1000., 9999.],
                        epsabs=1e-11, epsrel=1e-11)[0]
        self.assertTrue(3 < lower < integral)
        self.assertAlmostEqual(integral, 3.367981948269, places=8)
        self.assertGreater(exp(integral), 20)

    def test_bf(self):
        c = Q(1, 2)
        M = 4*c*c/(1-c*c)
        self.assertEqual(M, Q(4, 3))
        self.assertGreater(6-3*M, 0)
        self.assertGreater(5+M, 0)


if __name__ == '__main__':
    unittest.main()
