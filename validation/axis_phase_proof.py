"""Exact connection certificate for the constant-slice, j=0 static sector.

All arithmetic is in Q(sqrt(5)); endpoint evaluations and the determinant
are enclosed with rational intervals. No floating ODE or sampled sign test
is used in this certificate.
"""
from fractions import Fraction as F
from itertools import permutations
from math import isqrt


class Q5:
    """a+b*sqrt(5), using exact rational coefficients."""
    __slots__ = ('a', 'b')

    def __init__(self, a=0, b=0):
        if isinstance(a, Q5):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = F(a), F(b)

    def __add__(self, other):
        other = Q5(other)
        return Q5(self.a+other.a, self.b+other.b)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, other):
        return self+-Q5(other)

    def __rsub__(self, other):
        return Q5(other)+-self

    def __mul__(self, other):
        other = Q5(other)
        return Q5(self.a*other.a+5*self.b*other.b,
                  self.a*other.b+self.b*other.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Q5(other)
        den = other.a*other.a-5*other.b*other.b
        if not den:
            raise ZeroDivisionError('Zero in Q(sqrt(5))')
        return self*Q5(other.a/den, -other.b/den)

    def __rtruediv__(self, other):
        return Q5(other)/self

    def __bool__(self):
        return bool(self.a or self.b)

    def interval(self, digits=70):
        scale = 10**digits
        lo = F(isqrt(5*scale*scale), scale)
        hi = lo+F(1, scale)
        ends = self.a+self.b*lo, self.a+self.b*hi
        return min(ends), max(ends)


M0 = [[2,-1,0,-1,0], [0,0,0,0,0], [0,0,0,0,0],
      [4,-2,0,-2,0], [-4,0,8,-2,-4]]
M1 = [[0,1,-1,0,F(1,2)], [0,0,0,1,0], [0,0,0,0,1],
      [0,2,2,-2,0], [0,0,-8,0,4]]
M2 = [[0,0,1,0,F(-1,2)], [0,0,0,0,0], [0,0,0,0,0],
      [0,0,-2,0,0], [0,0,0,0,0]]


def matrix_linear(matrices, coefficients):
    return [[sum(Q5(a)*M[i][j] for a,M in zip(coefficients, matrices))
             for j in range(5)] for i in range(5)]


def shifted(M, diagonal):
    return [[Q5(M[i][j])+(diagonal if i == j else 0)
             for j in range(5)] for i in range(5)]


def product(M, vector):
    return [sum(a*b for a,b in zip(row,vector)) for row in M]


def solve(M, vector):
    A = [[Q5(a) for a in row]+[Q5(b)] for row,b in zip(M,vector)]
    for k in range(5):
        pivot = next(i for i in range(k,5) if A[i][k])
        A[k],A[pivot] = A[pivot],A[k]
        v = A[k][k]
        A[k] = [a/v for a in A[k]]
        for i in range(5):
            if i != k:
                v = A[i][k]
                A[i] = [a-v*b for a,b in zip(A[i],A[k])]
    return [row[-1] for row in A]


def magnitude(value):
    lo,hi = Q5(value).interval()
    return max(abs(lo),abs(hi))


def matrix_norm(M):
    return max(sum(magnitude(a) for a in row) for row in M)


def coefficients(side, initial, degree=64, alpha=0):
    """Frobenius coefficients after factoring z**alpha; z=x or 1-x."""
    alpha = Q5(alpha)
    if side == 'axis':
        assert not alpha
        A0,A1,A2 = M0,M1,M2
    elif side == 'outer':
        # Multiplying the h equation by -1 gives the same recurrence shape.
        A0 = matrix_linear((M0,M1,M2), (-1,-1,-1))
        A1 = matrix_linear((M1,M2), (1,2))
        A2 = matrix_linear((M2,), (-1,))
    else:
        raise ValueError('axis or outer')
    assert all(not a for a in product(shifted(A0,-2*alpha),initial)), 'indicial vector'
    values = [[Q5(a) for a in initial]]
    for n in range(1,degree+1):
        rhs = product(shifted(A1,2*(n-1+alpha)),values[-1])
        if n > 1:
            rhs = [a+b for a,b in zip(rhs,product(A2,values[-2]))]
        left = matrix_linear((A0,),(-1,))
        values.append(solve(shifted(left,2*(n+alpha)),rhs))
    # An explicit geometric majorant for all later coefficients.
    q = F(3,2)
    al,ah = alpha.interval()
    n = degree+1
    low = 2*(n+al)-matrix_norm(A0)
    high = 2*(n-1+ah)+matrix_norm(A1)+matrix_norm(A2)/q
    assert low > 0 and high <= q*low, 'tail induction starts too early'
    # high-q*low decreases linearly for subsequent n, so this one exact
    # inequality proves the recurrence bound for every n >= degree+1.
    K = max(max(map(magnitude,values[-1])),q*max(map(magnitude,values[-2])))
    tail = 3*K/F(2)**degree  # z=1/2, q*z=3/4
    middle = [sum(values[n][i]/F(2)**n for n in range(degree+1)) for i in range(5)]
    bounds = [(a.interval()[0]-tail,a.interval()[1]+tail) for a in middle]
    return dict(values=values,middle=middle,bounds=bounds,tail=tail,
                tail_margin=q*low-high)


def interval_product(a,b):
    choices = [x*y for x in a for y in b]
    return min(choices),max(choices)


def determinant(bounds):
    answer = (F(0),F(0))
    for perm in permutations(range(5)):
        term = (F(1),F(1))
        for i,j in enumerate(perm):
            term = interval_product(term,bounds[i][j])
        parity = sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))%2
        if parity:
            term = -term[1],-term[0]
        answer = answer[0]+term[0],answer[1]+term[1]
    return answer


def certificate(degree=64):
    """Enclose det(axis1,axis2,axis3,BF,fast/h**alpha) at x=h=1/2.

    The omitted factor (1/2)**alpha is strictly positive. Normalization
    preserves the zero/nonzero question but changes the determinant value.
    """
    axis = ([1,0,0,2,-2], [0,1,0,-1,F(1,2)], [0,0,1,0,2])
    alpha = Q5(F(1,2),F(1,2))
    outer = ([0,0,1,0,0], [1,-alpha,alpha-3,2*alpha+2,4*alpha-2])
    columns = [coefficients('axis',v,degree) for v in axis]
    columns += [coefficients('outer',outer[0],degree),
                coefficients('outer',outer[1],degree,alpha)]
    bounds = [[c['bounds'][i] for c in columns] for i in range(5)]
    lo,hi = determinant(bounds)
    assert lo > 0 or hi < 0, 'connection determinant not separated from zero'
    return dict(degree=degree,lower=lo,upper=hi,columns=columns)


if __name__ == '__main__':
    result = certificate()
    assert F(-22254,1000)<result['lower']<=result['upper']<F(-22253,1000)
    print('Exact constant-Y j=0 no-kernel certificate passed')
    print('Exact normalized determinant enclosure: (-22.254, -22.253)')
    print('Refined endpoints (rounded display):',float(result['lower']),float(result['upper']))
    print('Largest component tail (rounded display):',float(max(c['tail'] for c in result['columns'])))
