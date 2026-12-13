"""Finite integer certificates for the continuous NEC test and a contrast >20."""
from fractions import Fraction as Q
from math import factorial, isqrt

import numpy as np
from numpy.polynomial import Polynomial

from experiments.thick import C, D


def poly(*values):
    # Polynomial operations must use arbitrary-precision Python integers.
    return Polynomial(np.array(values, dtype=object))


def positive(p, a, b, den):
    """Test all coefficients in (den(1+x))^deg p((a+bx)/(den(1+x)))."""
    x, y = poly(a, b), poly(den, den)
    q, yp = poly(p.coef[-1]), poly(1)
    for c in p.coef[-2::-1]:
        yp = yp*y
        q = q*x+c*yp
    return (q.degree() == p.degree() and
            all(type(v) is int and v > 0 for v in q.coef))


def certificates():
    z = poly(0, 1)
    B, E = poly(1, D), poly(8, D)
    y = poly(1, 0, -1)
    H = C*D**7*z**8
    Q0 = 4*B-E*y
    PU = 4*B**8+H*Q0
    G = E*Q0+7*D*z*y+2*z**2*E*B
    PN = B*E*PU**2-H*(B**7+y*H)*G**2
    intervals = [(i, i+1, 4) for i in range(4)]+[(100, 101, 100)]
    for p in (PU, PN):
        for a, b, den in intervals:
            if not positive(p, a, b, den):
                raise ArithmeticError((p.degree(), a, b, den))
    if (B**7+y*H)(Q(101, 100)) >= 0:
        raise ArithmeticError("Need a turning point before 1.01")
    return PU.degree(), PN.degree(), len(intervals)


def contrast_lower(k=64):
    """Lower Riemann bound for -u(1), with a rational lower bound for each root."""
    total, scale = Q(0), 10**10
    for octave in range(1, 15):
        for i in range(k, 2*k):
            a, b = Q(i, k*2**octave), Q(i+1, k*2**octave)
            f = C*a*(D*a/(1+D*a))**7
            n = 1+7/(1+D*b)
            w = n*f/(1+(1-a*a)*f)
            total += (b-a)*isqrt(w*scale**2//1)/(2*b*scale)
    if total <= 3 or sum(Q(3**i, factorial(i)) for i in range(10)) <= 20:
        raise ArithmeticError("Insufficient contrast")
    return total


if __name__ == '__main__':
    print("Polynomial degrees and number of intervals:", certificates())
    print("Excursion exceeds 3, lower sum ~", float(contrast_lower()))
