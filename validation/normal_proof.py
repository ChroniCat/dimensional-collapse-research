"""Rational enclosure of the straight-trajectory source, including both signs of W'."""
from fractions import Fraction as Q
from math import factorial, isqrt

from solver.normal import CIRCLE, DELTA, AMPLITUDE


class I:
    """Closed rational intervals. Powers below only take nonnegative bases."""

    def __init__(self, a, b=None):
        self.lo, self.hi = Q(a), Q(a if b is None else b)
        if self.lo > self.hi:
            raise ValueError("Empty interval")

    @classmethod
    def box(cls, x):
        return x if isinstance(x, cls) else cls(x)

    def __add__(self, other):
        b = I.box(other)
        return I(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = I.box(other)
        terms = [a*c for a in (self.lo, self.hi) for c in (b.lo, b.hi)]
        return I(min(terms), max(terms))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = I.box(other)
        if b.lo <= 0:
            raise ValueError("Need positive denominator")
        return self*I(1/b.hi, 1/b.lo)

    def __rtruediv__(self, other):
        return I.box(other)/self

    def __pow__(self, k):
        if self.lo < 0 or type(k) is not int or k < 1:
            raise ValueError("Only positive integer powers of nonnegative intervals")
        return I(self.lo**k, self.hi**k)


def bounds(x, c=Q(9, 10), delta2=Q(1, 10**8)):
    # x^4=1+z²/d². This rationalizes both z² and f.
    return scaled_bounds(c, delta2*(x**4-1), 1/x**4, Q(3, 5)*(x**4-1)**2/x**7, I(1))


def scaled_bounds(c, zz, w, f, unit):
    return squared_bounds(c*c, zz, w, f, unit)


def squared_bounds(c2, zz, w, f, unit):
    """All tests are homogeneous in (f, unit), of degree 1 or 2."""
    y = 1-zz
    n = (1+7*w)/2
    n1 = -7*w*(1-w)
    n2 = 2*(2*w-1)*n1
    T = unit+y*f
    g = 1-n*y/4-n1*y/(4*n)+zz/2
    g1 = -n1*y/4+n*zz/2-(n2/n-n1*n1/(n*n))*y/4+n1*zz/(2*n)+zz
    U = unit+f*(1-n*y/4)
    W2 = -4*T*g1-2*g*((n+n1/n)*T+f*(n*y-2*zz))
    S = c2*g*g*n*f*T
    # Over both signs of W', these squared tests guarantee beta>0 and m²>0.
    H = 8*U-c2*W2
    # A square completion in the coupled metric/tangent scalar sector.
    d = Q(3, 2)+w
    e = 1+(n+n1/n)/2
    h = Q(3, 2)-y*d
    pos = (T*(3*zz+2*w*(1-y*w)-3*e+y*d*(2*e-d))
           +Q(9, 4)*(unit+f)-h*(unit+f-n*y*f/2))
    if y.lo > Q(1, 4):
        # Same expression times y. Reduces cancellation at the AdS end.
        h = 3*zz/2-y*w
        k = Q(1, 2)+zz-y*(n+n1/n)/2
        pos = (T*(3*y*zz + 2*y*w*(1-y*w) + h*(2*k-h))
               -y*h*(unit+f-n*y*f/2)-9*zz*unit/4)
    return (U, U*U-S, H, H*H-144*S, 3*(unit+f)-n*y*f, pos), T, n


def proof(second=False):
    if (CIRCLE, DELTA, AMPLITUDE) != (.9, 1e-4, 60.):
        raise ValueError("Re-derive certificates for changed parameters")
    c, delta2, limit, divisions = ((Q(1, 2), Q(1, 10**16), 10000, 10000) if second
                                    else (Q(9, 10), Q(1, 10**8), 100, 1000))
    # For these parameter sets, z=1 is just above limit.
    if not bounds(I(limit+1), c, delta2)[1].hi < 0:
        raise ArithmeticError("Missing turnaround")
    nodes, accepted = [I(1, limit+1)], 0
    while nodes:
        x = nodes.pop()
        tests, T, n = bounds(x, c, delta2)
        if all(test.lo > 0 for test in tests):
            accepted += 1
            continue
        if x.hi-x.lo < Q(1, 10**7):
            raise ArithmeticError((x.lo, x.hi, [float(v.lo) for v in tests]))
        half = (x.lo+x.hi)/2
        nodes.extend((I(x.lo, half), I(half, x.hi)))

    # Omit [limit,x(z=1)] which contributes strictly positively.
    scale, lower = 10**10, Q(0)
    for i in range(divisions):
        a = 1+Q((limit-1)*i, divisions)
        b = 1+Q((limit-1)*(i+1), divisions)
        # f increases, n and y decrease. T=1+y*f.
        f = Q(3, 5)*(b**4-1)**2/b**7
        T = 1+(1-(a**4-1)*delta2)*f
        n = (1+7/b**4)/2
        bound = Q(3, 5)*n/(b*T)
        lower += (b-a)*isqrt(bound*scale**2//1)/scale
    lower *= c
    if lower <= 3 or sum(Q(3**i, factorial(i)) for i in range(10)) <= 20:
        raise ArithmeticError("Contrast lower bound")
    return accepted, lower


if __name__ == "__main__":
    count, lower = proof()
    print("Certified intervals", count, "lower log contrast", float(lower))
