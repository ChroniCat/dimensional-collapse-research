"""Reconstruct four-dimensional equations and certify a negative normal direction."""
from fractions import Fraction
from math import exp, isqrt, sqrt
import unittest

import numpy as np

from experiments.thick import D
from solver.source import (C, EPS, DELTA, check_4d, cone, fields, reconstruct,
                           trajectory, trial, turn, wall)
from validation.thick_proof import certificates, contrast_lower


class Box:
    """Fixed-point interval arithmetic. Endpoints are arbitrary-precision integers."""
    S = 10**16

    def __init__(self, a, b=None):
        self.lo, self.hi = a, a if b is None else b
        if not (type(self.lo) is type(self.hi) is int and self.lo <= self.hi):
            raise ArithmeticError("integer interval required")

    @classmethod
    def box(cls, x):
        return x if isinstance(x, cls) else cls(x*cls.S)

    def __add__(self, x):
        x = self.box(x)
        return Box(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, x):
        return self+-self.box(x)

    def __rsub__(self, x):
        return -self+x

    def __mul__(self, x):
        x = self.box(x)
        p = [a*b for a in (self.lo, self.hi) for b in (x.lo, x.hi)]
        return Box(min(p)//self.S, -(-max(p)//self.S))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = self.box(x)
        if x.lo <= 0:
            raise ArithmeticError("only positive divisors are used")
        return self*Box(self.S**2//x.hi, -(-self.S**2//x.lo))

    def __rtruediv__(self, x):
        return self.box(x)/self

    def root(self):
        return Box(isqrt(self.lo*self.S), isqrt(self.hi*self.S)+1)


def negative_bound(count=2048, margin=900, percent=99, wide=False):
    """Darboux bound for (1-c²)(gradient + potential + margin*norm), c=percent/100."""
    left, right = Box.box(1)/2, Box.box(19)/20
    if wide:
        right = Box.box(99)/100
    c = Box.box(percent)/100
    ans = 0
    def point(i):
        return left+(right-left)*i/count
    for i in range(count):
        z = Box(point(i).lo, point(i+1).hi)
        y, y1 = 1-z*z, -2*z*z
        B = 1+D*z
        n = 1+7/B
        n1 = -7*D*z/(B*B)
        n2 = n1*(1-2*D*z/B)
        f = 100*z
        for _ in range(7):
            f = f*(D*z/B)
        T = 1+y*f
        U = 1+f*(1-n*y/4)
        T1 = f*(y1+y*n)
        g = 1-n*y/4-n1*y/(4*n)+z*z/2
        g1 = -(n1*y+n*y1+(n2/n-(n1/n)*(n1/n))*y+n1*y1/n)/4+z*z
        Wt = 2*(n*f*T).root()*g
        Wtt = -4*T*g1-2*(T*(n+n1/n)+T1)*g
        M = (8*U-6*c*Wt-c*c*Wtt)/2
        ds, b2 = 1/(z*(y*T).root()), y/(z*z)
        h, dh = (z-left)*(right-z), left+right-2*z
        if wide:
            dh = (z-left)*(z-left)*(3*(right-z)-(z-left))
            h = h*(z-left)*(z-left)
        ans += ((1-c*c)*(b2*dh*dh/ds+margin*ds*h*h)+b2*M*ds*h*h).hi
    return Fraction(ans, count*Box.S)*(Fraction(49, 100) if wide else Fraction(9, 20))


def excursion_upper(k=512):
    """Rational upper sum for the seed excursion, including the asymptotic tail."""
    total = Fraction(isqrt(8*100*D**7)+1, 8*2**56)
    scale = 10**10
    for octave in range(1, 15):
        for i in range(k, 2*k):
            a, b = Fraction(i, k*2**octave), Fraction(i+1, k*2**octave)
            f = 100*b*(D*b/(1+D*b))**7
            n = 1+7/(1+D*a)
            s = n*f/(1+(1-b*b)*f)
            total += (b-a)*(isqrt(s*scale**2//1)+1)/(2*a*scale)
    return total


class Source(unittest.TestCase):
    def test_continuous_bounds(self):
        self.assertEqual(certificates(), (11, 26, 5))
        self.assertEqual((C, EPS, DELTA), (.99, .12, .01))
        self.assertGreater((contrast_lower()-Fraction(6, 100))*Fraction(99, 100), 3)

    def test_four_geometry(self):
        for z in (.0001, .0002, .0004, .0006, .00072, .001, .1, .4, .7, .9, .99):
            r = check_4d(z, .001)
            for k in ('rho', 'ds', 'theta', 'scalar'):
                self.assertLess(abs(r[k]), 1e-7)

    def test_hessian(self):
        # Differentiate the off-trajectory potential at fixed w or fixed u.
        for z in (.0002, .00045, .0006, .001, .3, .7, .9):
            h = 1e-5*z
            L, O, R = [wall(x) for x in (z-h, z, z+h)]
            def gradient(row):
                a, b = row['A']*exp(-2*row['u']), row['B']*exp(-4*row['u'])
                c = row['c']
                d = sqrt(1-c*c)
                return np.array([-2*a-4*b, (row['Wt']-c*(-2*a-4*b))/d])
            gp = (gradient(R)-gradient(L))/(R['t']-L['t'])
            c, d = O['c'], sqrt(1-O['c']**2)
            rot = np.array([[c, d], [d, -c]])
            H = 2*rot@np.array([[O['tangent'], O['mix']], [O['mix'], O['normal']]])@rot.T
            np.testing.assert_allclose(gp, H@rot[:, 0], rtol=1e-6, atol=1e-6)
            self.assertAlmostEqual(H[0, 0], 4*O['A']*exp(-2*O['u'])+16*O['B']*exp(-4*O['u']), places=8)

    def test_vacuum(self):
        for t, branch in [(0., 1), (2*turn(), -1)]:
            r = reconstruct(t, 0., branch)
            np.testing.assert_allclose([r[k] for k in ('radius', 'A', 'B', 'tangent', 'normal', 'mix')],
                                       [1., -2., 1., 8., 4., 0.], atol=1e-13)

    def test_kinetic_and_cone(self):
        rows = list(cone())
        self.assertTrue(all(r['B'] > 0 for r in rows))
        self.assertLess(wall(1.)['radius'], .05)
        self.assertEqual(rows[32]['Wt'], 0.)
        for i, r in enumerate(rows):
            self.assertAlmostEqual(r['radius'], rows[-i-1]['radius'], places=11)
            self.assertAlmostEqual(r['w']+rows[-i-1]['w'], 2*rows[32]['w'], places=11)
        for t in (-.003, -.09, -2., turn()+.004, turn(), turn()-.008, 2*turn()+.1):
            h = 1e-7
            du, dw = (np.array(fields(t+h))-np.array(fields(t-h)))/(2*h)
            self.assertAlmostEqual(du**2+dw**2, 1., places=6)
            self.assertAlmostEqual(du, trajectory(t)[0], places=6)

    def test_four_interior(self):
        # Independent four-dimensional evolution equations in the physical FRW clock.
        rows = list(cone(1025))
        x = np.array([[row['a']/row['radius'], row['radius'], row['w'],
                       row['A'], row['B'], row['t3']] for row in rows])
        for i in (80, 200, 400, 490, 500, 512, 522, 534, 624, 824, 944):
            m, n, o, p, q = x[i-2:i+3]
            v = (m-8*n+8*p-q)/12
            a = (-m+16*n-30*o+16*p-q)/12
            L, r, w, A, B, t3 = o
            H = v[-1]/r
            f = v/H
            g = (a-v*(a[-1]/v[-1]-v[1]/r))/(H*H)
            L1, r1 = f[0]/L, f[1]/r
            L2, r2 = g[0]/L, g[1]/r
            errors = [-2*L2-r2-2*f[2]**2+A, L2+L1*L1+L1*r1-1/L**2-A,
                      r2+2*L1*r1-A-2*B/r**2,
                      2*(g[2]+(2*L1+r1)*f[2])+(f[3]+f[4]/r**2)/f[2]]
            np.testing.assert_allclose(errors, 0., atol=1.e-6)

    def test_full_plateau_family(self):
        # A plateau that bounds the whole field speed and reaches 20-fold
        # contrast needs c>.95. The wide trial excludes the entire range.
        log20_lower = sum(2*Fraction(19, 21)**j/j for j in range(1, 201, 2))
        self.assertLess(excursion_upper()*Fraction(95, 100), log20_lower)
        for p in (95, 100):
            self.assertLess(negative_bound(percent=p, margin=20, wide=True), 0)

    def test_negative(self):
        self.assertLess(negative_bound(), 0)
        self.assertLess(trial()['quotient'], -1000)


if __name__ == '__main__':
    unittest.main()
