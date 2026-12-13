"""Two ordinary four-dimensional scalars on a bent trajectory in the reduced theory."""
from functools import lru_cache
from math import exp, pi, sqrt

from experiments.thick import D, excursion, factors, integral, interior

C = .99
EPS = .12
DELTA = .01


@lru_cache(maxsize=1)
def turn():
    return interior(3)[1]['u']


def trajectory(t):
    """Return c=du/dt and its first two derivatives. t is the seed field."""
    h = t-turn()
    if abs(h) < DELTA:
        s = h/DELTA
        return (C*s*(35-35*s*s+21*s**4-5*s**6)/16,
                C*35*(1-s*s)**3/(16*DELTA),
                -C*210*s*(1-s*s)**2/(16*DELTA**2))
    sign = 1 if h > 0 else -1
    x = t if sign == 1 else 2*turn()-t
    s = -x/EPS
    if s >= 1:
        return sign*C, 0., 0.
    if s <= 0:
        return 0., 0., 0.
    return (sign*C*s**4*(35-84*s+70*s*s-20*s**3),
            -C*140*s**3*(1-s)**3/EPS,
            sign*C*420*s*s*(1-s)**2*(1-2*s)/EPS**2)


def fields(t):
    """Integrate u and w from the first AdS boundary. w is strictly monotone."""
    if t > 0 or t < 2*turn():
        raise ValueError("t is outside the reconstructed interval")
    grid = [0., *(v for v in (-EPS, turn()+DELTA, turn()-DELTA, 2*turn()+EPS)
                  if v > t), t]
    def c(x):
        return trajectory(x)[0]
    def d(x):
        return sqrt(1-c(x)**2)
    return tuple(sum(integral(fun, a, b) for a, b in zip(grid, grid[1:]))
                 for fun in (c, d))


def seed(z, sign=1):
    """W, W', W'', K=(grad t)^2, K' on one branch. Primes denote d/dt."""
    y, n, f, T, U, g = factors(z)
    if T < -1e-11 or z < 0 or sign not in (-1, 1):
        raise ValueError("outside seed geometry")
    T = 0. if abs(T) < 1e-11 else T  # exact turnaround, within root precision
    # Suffix 1 denotes z*d/dz, which stays regular at the horizon and turnaround.
    y1 = -2*z*z
    n1 = -7*D*z/(1+D*z)**2
    n2 = n1*(1-2*D*z/(1+D*z))
    T1 = f*(y1+y*n)
    g1 = -.25*(n1*y+n*y1+(n2/n-(n1/n)**2)*y+n1*y1/n)+z*z
    p = sign*sqrt(n*f*T)
    return (-U, 2*p*g, -4*T*g1-2*(T*(n+n1/n)+T1)*g,
            n*f*y/4, -.5*p*(y1+y*(n+n1/n)))


def reconstruct(t, z, sign=1):
    W, Wt, Wtt, K, Kt = seed(z, sign)
    u, w = fields(t)
    c, dc, ddc = trajectory(t)
    d = sqrt(1-c*c)
    Vu = c*Wt+2*dc*K
    A = exp(2*u)*(2*W+Vu/2)
    B = exp(4*u)*(-W-Vu/2)
    # Components in the moving orthonormal frame T=(c,d), N=(d,-c).
    turn_rate = dc/d
    rate_prime = ddc/d+c*dc**2/d**3
    Htt = Wtt-2*turn_rate**2*K
    Htn = 2*rate_prime*K+2*turn_rate*Kt+turn_rate*Wt
    Hnn = (-8*W-6*Vu-c*c*Htt-2*c*d*Htn)/(d*d)
    return dict(z=z, t=t, u=u, w=w, radius=exp(u), c=c, dc=dc, K=K,
                W=W, Wt=Wt, Wtt=Wtt, Vu=Vu, A=A, B=B,
                tangent=Htt/2, mix=Htn/2, normal=Hnn/2)


def wall(z):
    if not 0 < z <= 1:
        raise ValueError("need 0<z<=1 for the exterior")
    return dict(b=sqrt(1-z*z)/z, **reconstruct(-excursion(z), z))


def cone(count=65):
    for row in interior(count):
        a = row['a']
        z = 1/sqrt(1-a*a)
        t = turn() if abs(row['v']-pi/2) < 1.e-14 else row['u']
        yield dict(v=row['v'], t3=row['t3'], a=a,
                   **reconstruct(t, z, (1 if row['v'] <= pi/2 else -1)))


def normal_mass(z, c=C):
    """Straight-part expression only. This is not the Hessian on bends."""
    W, Wt, Wtt, _, _ = seed(z)
    return (-8*W-6*c*Wt-c*c*Wtt)/(2*(1-c*c))


def trial(c=C, left=.5, right=.95):
    """Quadratic trial vector for the straight, exterior normal sector."""
    def terms(z):
        y, n, f, T, U, g = factors(z)
        ds = 1/(z*sqrt(y*T))
        b2 = y/z**2
        h, dh = (z-left)*(right-z), left+right-2*z
        return ds*h*h, b2*dh*dh/ds, b2*ds*h*h*normal_mass(z, c)
    norm, grad, potential = (integral(lambda z: terms(z)[i], left, right) for i in range(3))
    return dict(c=c, left=left, right=right, norm=norm, grad=grad,
                potential=potential, quotient=(grad+potential)/norm)


def check_4d(z, step=1e-4):
    """Centered fourth-order differences in log b on the actual four-metric."""
    import numpy as np
    b = sqrt(1-z*z)/z
    def values(j):
        r = b*exp(j*step)
        x = 1/sqrt(1+r*r)
        row = wall(x)
        L = r/row['radius']
        H = L/sqrt(1+r*r*(1+factors(x)[2]))
        return np.array([L, row['radius'], row['w'], row['A'], row['B'], H])
    m, n, center, p, q = [values(j) for j in (-2, -1, 0, 1, 2)]
    L, r, w, A, B, H = center
    first = (m-8*n+8*p-q)/(12*step*H)
    second = (-m+16*n-30*center+16*p-q)/(12*step**2*H**2)-first*first[-1]/H
    l, k = first[0]/L, first[1]/r
    ll, kk = second[0]/L, second[1]/r
    rhs = (first[3]+first[4]/r**2)/first[2]
    return dict(z=z, step=step,
                rho=-2*ll-kk-2*first[2]**2-A,
                ds=1/L**2-ll-l*l-l*k-A,
                theta=-kk-2*l*k-A-2*B/r**2,
                scalar=2*(second[2]+(2*l+k)*first[2])-rhs)
