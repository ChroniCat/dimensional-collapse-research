"""Reconstruct a two-scalar straight wall and examine independent stability tests."""
import argparse
from math import sqrt, exp, log
from pathlib import Path
import numpy as np

from experiments.run import write
from solver.normal import geo, radius, reconstructed, potential, tangent, vacuum, ORTHO, CIRCLE


def exterior():
    for z in np.unique(np.r_[np.geomspace(1e-7, .1, 121), np.linspace(.1, 1., 101)]):
        y, n, f, T, g, nq = geo(z)
        u, w, A, B = reconstructed(z)
        W, W1, W2, beta, m2 = potential(z)
        yield dict(z=z, b=sqrt(y)/z, radius=exp(u), u=u, w=w, A=A, B=B, W=W,
                   W1=W1, W2=W2, beta=beta, normal_mass2=m2,
                   geometric_term=(3*(1+f)-n*y*f)/4,
                   tangent_margin=tangent(z)[-1])


def asymptotic():
    for outer in (1., 1/4, 1/6, 1/7, 1/8):
        for ell in range(11):
            mat = vacuum(ell, outer)
            low, high = np.linalg.eigvalsh(mat)
            yield dict(outer=outer, ell=ell, k=ell/outer, lower=low, upper=high,
                       bf_margin=1+low, passes=bool(low >= -1))


def check(z, step):
    """Direct spacelike warped-product Ricci and scalar equations in proper radius.

    Differentiate L=e^-u b, r=e^u, w, A and B. No seed derivatives enter.
    """
    q = log(sqrt(1-z*z)/z)
    def values(j):
        b = exp(q+j*step)
        zz = 1/sqrt(1+b*b)
        u, w, A, B = reconstructed(zz)
        L = b*exp(-u)
        jac = sqrt(1+b*b*(1+geo(zz)[2]))/L
        return np.array([L, exp(u), w, A, B, jac])
    l2, l, o, r, r2 = [values(j) for j in range(-2, 3)]
    L, R, w, A, B, J = o
    v = (l2-8*l+8*r-r2)/(12*step)
    a = (-l2+16*l-30*o+16*r-r2)/(12*step**2)
    dl, dr, dw, da, db, dj = J*v
    ddl, ddr, ddw = (J**2*a+dj*v)[:3]
    # R_{rho rho}, R_{dS}/g_{dS}, R_{theta theta}/g_{theta theta}
    return dict(z=z, step=step, radial=abs(-2*ddl/L-ddr/R-2*dw**2-A),
                slice=abs(1/L**2-ddl/L-(dl/L)**2-dl*dr/(L*R)-A),
                circle=abs(-ddr/R-2*dr*dl/(L*R)-A-2*B/R**2),
                scalar=abs(ddw+(2*dl/L+dr/R)*dw-(da+db/R**2)/(2*dw)))


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, "normal_wall", exterior())
    write(folder, "normal_vacuum", asymptotic())
    write(folder, "normal_checks", (check(z, h) for z in
          (3e-5, 1e-4, 4e-4, .003, .02, .1, .25, .5, .75, .9, .99)
          for h in (.008, .004, .002, .001)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
