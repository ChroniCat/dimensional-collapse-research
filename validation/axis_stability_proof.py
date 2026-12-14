"""Exact Bernstein certificate for the regular-axis polar remainder."""
from fractions import Fraction as F
from itertools import permutations
from math import comb


def add(a, b):
    n = max(len(a), len(b))
    return tuple((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n))


def mul(a, b):
    c = [F(0)]*(len(a)+len(b)-1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            c[i+j] += v*w
    return tuple(c)


def times(a, s):
    return tuple(s*v for v in a)


def determinant(M):
    result = (F(0),)
    n = len(M)
    for p in permutations(range(n)):
        inversions = sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        term = (F((-1)**inversions),)
        for i in range(n):
            term = mul(term, M[i][p[i]])
        result = add(result, term)
    result = list(result)
    while len(result)>1 and result[-1] == 0:
        result.pop()
    return tuple(result)


def bernstein(p):
    n = len(p)-1
    return tuple(sum(F(p[j])*F(comb(i,j),comb(n,j)) for j in range(i+1))
                 for i in range(n+1))


def polynomial_matrix(k):
    """K = diag(1,1,1-x,1+x) D M D, with positive D specified in the note."""
    z, x, h, plus = (F(0),), (F(0),F(1)), (F(1),F(-1)), (F(1),F(1))
    d = (F(k*k+4),F(-5),F(6))
    cross = (F(-4*k),F(8*k))
    edge = (F(0),F(0),F(8))
    e23 = (F(0),F(-4*k),F(-8*k))
    p22 = times(mul(x, (F(k*k+1),F(5),F(-6))),2)
    p33 = times(mul(x, (F(k*k+1),F(2*k*k+7),F(k*k+1),F(5),F(6))),2)
    return [[d,cross,edge,z],
            [cross,d,z,edge],
            [mul(h,edge),z,p22,mul(h,e23)],
            [z,mul(plus,edge),mul(plus,e23),p33]]


def certificate():
    rows = []
    for k in (0,1,2):
        M = polynomial_matrix(k)
        for n in range(1,5):
            p = determinant([r[:n] for r in M[:n]])
            b = bernstein(p)
            if min(b)<0 or max(b)<=0:
                raise ArithmeticError((k,n,p,b))
            rows.append(dict(j=k,minor=n,degree=len(p)-1,zeros=b.count(0),
                             min_positive=float(min(v for v in b if v>0)),
                             midpoint=float(sum(c*F(1,2)**i for i,c in enumerate(p)))))
    return rows


if __name__ == '__main__':
    for row in certificate():
        print(row)
    print('All 12 polynomial determinants positive for 0 < x < 1')
