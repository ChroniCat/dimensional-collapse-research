"""An inverse thick-wall solution with de Sitter slices and a regular FRW patch."""

import argparse
from math import exp, sqrt, pi, log, cos, sin, cosh
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from experiments.run import write

D = 10_000
C = 100


def factors(z):
    """z=1/sqrt(1+b²). In the future cone use b²=-a²."""
    y = 1-z*z
    n = 1+7/(1+D*z)
    f = C*z*(D*z/(1+D*z))**7
    T = 1+y*f
    U = 1+f*(1-n*y/4)
    g = 1-n*y/4+7*D*z*y/(1+D*z)**2/n/4+z*z/2
    return y, n, f, T, U, g


def slope(z):
    """-du/dz, positive on the first branch."""
    if z == 0:
        return 0.
    y, n, f, T, U, g = factors(z)
    return sqrt(n*f/T)/(2*z)


def integral(f, a, b):
    if b == a:
        return 0.
    return quad(f, a, b, epsabs=3e-13, epsrel=3e-13, limit=120)[0]


def excursion(z):
    if not 0 <= z <= 1:
        raise ValueError("Use interior() for the FRW branch")
    grid = [0., *(p for p in (1/D, 10/D, 100/D, .1, .9) if p < z), z]
    return sum(integral(slope, a, b) for a, b in zip(grid, grid[1:]))


def exterior(z):
    y, n, f, T, U, g = factors(z)
    u = -excursion(z)
    b = sqrt(y)/z
    return dict(z=z, b=b, u=u, radius=exp(u), F=1+f, V=-U,
                nec_minus=2*U-2*sqrt(n*f*T)*abs(g),
                azimuth_0=b*exp(-u), azimuth_3=b*exp(-u)*cosh(3.))


def outer_tables():
    z0 = brentq(lambda z: excursion(z)-log(20), 0., 1., xtol=1e-14)
    grid = np.unique(np.r_[np.geomspace(1e-6, .1, 81), np.linspace(.1, 1., 101), z0])
    return [exterior(z) for z in grid]


def inside_scale():
    """Root of 1-a² F at maximum scale in the open FRW region."""
    def energy(a):
        return 1-a*a*(1+factors(1/sqrt(1-a*a))[2])
    return brentq(energy, 0., .13, xtol=1e-15)


def interior(count=65):
    # a=a_max sin(v) makes the turnaround integrable with smooth limits.
    # Evaluate 1-a²F(a) as cos²(v)[1+a² (F_* - F)/(a_*²-a²) * a_*²].
    # The divided difference of f=C D^7/(D+w)^7 / w, w=sqrt(1-a²),
    # is formed by a factorized polynomial difference, even at the root.
    top = inside_scale()
    w0 = sqrt(1-top**2)
    f0 = factors(1/w0)[2]

    def rates(v):
        a = top*sin(v)
        w = sqrt(1-a*a)
        y, n, f, T, U, g = factors(1/w)
        ratio = (D+w0)/(D+w)
        df = f0*(1/w + w0/w*sum(ratio**k for k in range(7))/(D+w))/(w+w0)
        dt = top/sqrt(1+a*a*top**2*df)
        du = -.5*a*sqrt(n*f)*dt/w
        return dt, du

    t, u = 0., -excursion(1.)
    out = []
    v0 = 0.
    for v in np.linspace(0., pi, count):
        t += integral(lambda x: rates(x)[0], v0, v)
        u += integral(lambda x: rates(x)[1], v0, v)
        v0 = v
        a = top*sin(v) if v < pi else 0.
        z = 1/sqrt(1-a*a)
        y, n, f, T, U, g = factors(z)
        out.append(dict(v=v, t3=t, a=a, u=u, radius=exp(u), V=-U,
                        u_t=-.5*a*z*sqrt(n*f), nec_minus=2*U-2*sqrt(n*f*max(0., T))*abs(g)))
    return out


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, 'thick_exterior', outer_tables())
    write(folder, 'thick_interior', interior())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
