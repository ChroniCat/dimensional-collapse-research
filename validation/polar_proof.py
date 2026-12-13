"""Outward binary64 enclosures for the exterior of the normal straight wall."""
from fractions import Fraction as Q
import numpy as np


def down(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


class I:
    """Intervals, using nextafter on separate basic IEEE 754 operations."""
    __array_priority__ = 100

    def __init__(self, a, b=None):
        self.l = np.asarray(a, dtype=np.float64)
        self.h = self.l if b is None else np.asarray(b, dtype=np.float64)

    @classmethod
    def box(cls, x):
        return x if isinstance(x, cls) else cls(x)

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        x = I.box(other)
        return I(down(self.l+x.l), up(self.h+x.h))

    __radd__ = __add__

    def __sub__(self, other):
        return self+-I.box(other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        x = I.box(other)
        p, q, r, s = self.l*x.l, self.l*x.h, self.h*x.l, self.h*x.h
        return I(down(np.minimum(np.minimum(p,q), np.minimum(r,s))),
                 up(np.maximum(np.maximum(p,q), np.maximum(r,s))))

    __rmul__ = __mul__

    def __truediv__(self, other):
        x = I.box(other)
        if not np.all(x.l > 0):
            raise ArithmeticError('nonpositive denominator')
        return self*I(down(1/x.h),up(1/x.l))

    def __rtruediv__(self, other):
        return I.box(other)/self

    def __pow__(self, n):
        if n == 2:
            a, b = self.l*self.l, self.h*self.h
            return I(np.where((self.l<=0)&(self.h>=0), 0., down(np.minimum(a,b))),
                     up(np.maximum(a,b)))
        if n == 4:
            return (self**2)**2
        raise ValueError(n)

    def root(self):
        if not np.all(self.h >= 0):
            raise ArithmeticError("empty nonnegative intersection")
        return I(np.maximum(0., down(np.sqrt(np.maximum(0., self.l)))), up(np.sqrt(self.h)))

    def size(self):
        return np.maximum(abs(self.l),abs(self.h))


def coeff(x, cone=False):
    """All q potentials expressed via x and arithmetic with square roots."""
    c, d = I(9)/10, (I(19)/100).root()
    X = (x**4-1)/10**8
    y, w = 1-X, 1/x**4
    n = (1+7*w)/2
    n1 = -7*w*(1-w)
    n2 = 2*(2*w-1)*n1
    n3 = 2*((2*w-1)*n2+4*n1**2/7)
    f = 3*x*(1-w)**2/5
    T = 1+y*f
    T1 = f*(y*n-2*X)
    T2 = f*(y*(n**2+n1)-4*X*(n+1))
    a = n+n1/n
    a1 = n1+n2/n-(n1/n)**2
    a2 = n2+n3/n-3*n2*n1/n**2+2*(n1/n)**2*n1/n
    g = 1-a*y/4+X/2
    g1 = -a1*y/4+X*(1+a/2)
    g2 = -a2*y/4+X*(2+a+a1)
    W = -1-f*(1-n*y/4)
    W1 = 2*g*(n*f*T).root()
    W2 = -4*T*g1-2*g*(a*T+T1)
    W2q = y*(4*(T1*g1+T*g2)+2*g1*(a*T+T1)+2*g*(a1*T+a*T1+T2))
    B = -W-c*W1/2
    Bw = (4*c*B-W1-c*W2/2)/d
    N = (-8*W-6*c*W1-c**2*W2)/(2*d**2)
    t2 = y/T
    P2 = y*n*f/4
    s = y*(n*f/T).root()/2
    U = X/T
    j = -U-2*s**2
    sq = s*(X-y*a/2-j)
    jq = 2*U*(1+j)-4*s*sq
    jb0 = -(W1+c*W2/2)*s/B
    jb = 2*c*s+jb0/2
    jbq = 2*c*sq-((W2*s+c*W2q/2)*s+(W1+c*W2/2)*sq)/(2*B)-jb0**2/2
    factor = (1545-2262*w+434*w**2)/100
    h = y*factor
    hq = 2*y*X*factor + y*(-2262+868*w)/100*2*y*w*(1-w)
    common = (1+j/2)**2+jq/2-U/4-h**2-hq
    H = common+t2*(-4*W-3*c*W1+4*c**2*P2)
    V = common+t2*(d**2*W2/2+c**2*N+4*d**2*P2)
    D = common+4*t2*B+(2+j+jb)*jb+jbq
    hv = t2*(d*W1-4*c*d*P2+Bw)
    jd = 4*(B*t2).root()*(1-2*c*s+jb)
    hj = 4*(1-2*c*s)
    vd = -Bw*(t2/B).root()
    if cone:
        # Divide H,V,D by y analytically before enclosing at the cone.
        sy = (n*f/T).root()/2
        sqy = sy*(X-y*a/2-j)
        Jy = (1+f)/T-2*y*sy**2
        jby = 2*c*sy-(W1+c*W2/2)*sy/(2*B)
        jbqy = (2*c*sqy-((W2*s+c*W2q/2)*sy+(W1+c*W2/2)*sqy)/(2*B)
                -y*((W1+c*W2/2)*sy/B)**2/2)
        cy = (Jy/2+y*Jy**2/4+U*Jy-2*sy*sq+(1+f)/(4*T)
              -y*factor**2-2*X*factor-2*y*(-2262+868*w)/100*w*(1-w))
        bound = [cy+(-4*W-3*c*W1+4*c**2*P2)/T,
                 cy+(d**2*W2/2+c**2*N+4*d**2*P2)/T,
                 cy+4*B/T+(2+j+jb)*jby+jbqy, (d*W1-4*c*d*P2+Bw)/T]
        return (max(a.size() for a in bound), sy, jby, (W1+c*W2/2)*sy/B,
                B, Bw/(B*T).root(), f, n/(x*T))
    return H,V,D,hv,jd,hj,vd,t2,n/(x*T),h**2+hq,U


def grid():
    return np.unique(np.r_[np.linspace(1,1.2,20001),np.geomspace(1.2,99,8001),
                           np.linspace(99,99.998,1501)])


def radius(grid, kernel):
    # Enclose integral for every subinterval. Use a uniform forward-error
    # bound for sequential addition of nonnegative summands.
    length = I(grid[1:])-I(grid[:-1])
    vals = length*(3*kernel/5).root()*9/10
    err = I(len(grid))/2**51
    sums = I(np.r_[0.,np.cumsum(vals.l)[:-1]], np.cumsum(vals.h))*(1+I(-err.h,err.h))
    x = sums/2**24
    out = I((1-x).l,(1/(1+x)).h)
    for _ in range(24):
        out = out**2
    return out


def cone_end():
    """At v=54 a degree-five derivative minorant is already positive."""
    c, a = Q(1), Q(7, 4)
    partial = Q(0)
    for n in range(6):
        # F(v)=exp(-v/2)*sum c_n v^n. Drop the positive n=1 term.
        if n != 1:
            partial += ((n-a)/(n+1)-Q(501, 1000))*c*54**n
        c *= (n-a)/(n+1)**2
    if partial <= 0:
        raise ArithmeticError(partial)
    return partial


def pivots(K, H, V, D, C, E, U, W):
    """Verify positivity of all four pivots and monotonicity in K."""
    mono = down(2*K.l-np.maximum(U.size(),W.size()))
    p = K**2+H
    q = K**2+V
    s = K**2+D
    a = K*U
    b = K*W
    # Eliminate h then j then v.
    p2 = p-a**2/p
    q = q-C**2/p
    c = -a*C/p
    q2 = q-c**2/p2
    b2 = b-E*c/p2
    s2 = s-E**2/p2
    s3 = s2-b2**2/q2
    margins = [np.min(v) for v in (mono,p.l,p2.l,q2.l,s3.l)]
    if not min(margins) > 0 or not np.all(np.isfinite(margins)):
        raise ArithmeticError(margins)

    return margins


def integral(g, x, y, w, l, h, value):
    region = (h.h>=0)&(l.h>=0)
    # dq/dx in absolute value is 2/[x y (1-w)].
    integ = I(value.l[region],value.h[region])*I(
        down(g[1:]-g[:-1])[region],up(g[1:]-g[:-1])[region])*2
    denom = x*y*(1-w)
    integ = integ/I(denom.l[region],denom.h[region])
    upper = np.where((l.l[region]>0)&(h.l[region]>0), integ.h, np.maximum(0.,integ.h))
    pos = upper[upper>0].sum()
    neg = upper[upper<0].sum()
    eps = I(len(g))/2**51
    total = I(pos)*(1+eps)+I(neg)*(1-eps)
    if not total.h < 0:
        raise ArithmeticError(total.h)
    return total.h


def cap_bounds(g, r):
    lim,sy,jby,logb,B,bw,f,kern = coeff(I(g[-1],100.000001), True)
    cap = (lim,sy.size(),jby.size(),logb.size(),B.h,bw.size(),f.h,kern.h)
    if not all(x<y for x,y in zip(cap,(1000,3,12,16,60,9,61,1))):
        raise ArithmeticError(cap)
    # From the cutoff x_* to x_e, width <0.0021 and c*sqrt(.6*kernel)<1.
    if not (.0445 < r.l[-1] and r.h[-1] < .046):
        raise ArithmeticError('radius')
    cone_end()
    return cap


def exterior():

    g = grid()
    H,V,D,C,E,U,W,t2,kernel,shift,mass = coeff(I(g[:-1],g[1:]))
    r = radius(g,kernel)
    K = 8*t2.root()/r**2
    margins = pivots(K, H, V, D, C, E, U, W)
    # k=7. Scaled field X=(0,0,9,10) (w-3/10)^2 (999/1000-w).
    x = I(g[:-1],g[1:])
    w = 1/x**4
    y = 1-(x**4-1)/10**8
    l, h = w-I(3)/10,I(999)/1000-w
    f = l**2*h
    df = (2*l*h-l**2)*2*y*w*(1-w)
    K7 = K*7/8
    value = 181*df**2+f**2*(81*V+100*D+180*K7*W+181*(K7**2+shift+mass*(2000000000+.25)))
    bound = integral(g, x, y, w, l, h, value)
    return len(g)-1, margins, bound, cap_bounds(g, r)


def bracket():
    """Convex trial on [7,7.94] and a positive exterior for k >= 7.98."""
    g = grid()
    H,V,D,C,E,U,W,t2,kernel,shift,mass = coeff(I(g[:-1],g[1:]))
    r = radius(g,kernel)
    x = I(g[:-1],g[1:])
    w = 1/x**4
    y = 1-(x**4-1)/10**8
    l, h = w-I(4)/10, I(9999)/10000-w
    f = l**2*h
    df = (2*l*h-l**2)*2*y*w*(1-w)
    a,b,c,d = -10,-2,93,100
    norm = a*a+b*b+c*c+d*d
    bounds = []
    for k in (700, 794):
        K = I(k)/100*t2.root()/r**2
        potential = (a*a+b*b)*H+c*c*V+d*d*D+2*(a*b*K*U+c*d*K*W+a*c*C+b*d*E)
        value = norm*df**2+f**2*(potential+norm*(K**2+shift+mass*(3+.25)))
        bounds.append(integral(g, x, y, w, l, h, value))
    K = I(798)/100*t2.root()/r**2
    return bounds, pivots(K, H, V, D, C, E, U, W), cap_bounds(g, r)


if __name__ == '__main__':
    print(exterior())
    print(bracket())
