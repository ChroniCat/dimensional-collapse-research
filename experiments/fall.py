"""A freely falling infinitesimal ball in the backreacting thick wall."""

import argparse
from math import exp, sqrt, log, cosh, acosh, tanh
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

from experiments.thick import D, factors, exterior, excursion
from experiments.run import write


def level(radius):
    z = brentq(lambda z: excursion(z)+log(radius), 0., 1., xtol=1e-15)
    return exterior(z)


def geometry(b, u):
    z = 1/sqrt(1+b*b)
    y, n, f, T, U, g = factors(z)
    G = 1+b*b*(1+f)
    uq = .5*y*sqrt(n*f/T)
    nq = 7*D*z*y/(1+D*z)**2
    Tq = y*f*(2*z*z-n*y)
    uqq = uq*(2*z*z+.5*(nq/n-n*y-Tq/T))
    Gq = 2*(G-1)-b*b*n*y*f
    L = b*exp(-u)
    Lr = sqrt(G)*(1-uq)
    tidal = -G/L**2*(Gq/(2*G)*(1-uq)-uqq)
    return L, Lr, uq, tidal


def fall(initial=.9, end=.05, size=101, events=False):
    start, stop = level(initial), level(end)
    if initial <= end:
        raise ValueError("Choose decreasing circle radii")
    E = start['azimuth_0']
    def rhs(p, state):
        q, u, tau, clock, X, P = state
        L, Lr, uq, tidal = geometry(exp(q), u)
        speed = -tanh(p)/(1-uq)
        rate = L/(cosh(p)*Lr)
        return [speed, speed*uq, 1/Lr, rate, rate*P, rate*tidal*X]
    def focus(p, state):
        return state[4]
    p1 = acosh(E/stop['azimuth_0'])
    t = np.linspace(0., p1, size)
    sol = solve_ivp(rhs, (0., p1), [log(start['b']), log(initial), 0., 0., 1., 0.],
                    t_eval=t, events=focus, method='DOP853', rtol=1e-12, atol=1e-14, max_step=.05)
    if not sol.success:
        raise ArithmeticError(sol.message)
    sample = zip(sol.t_events[0], sol.y_events[0]) if events else zip(t, sol.y.T)
    for p, (q, u, tau, clock, X, P) in sample:
        b = exp(q)
        L = b*exp(-u)
        Y = L*cosh(tau)/E
        Z = exp(u)/initial
        yield dict(initial=initial, p=p, b=b, radius=exp(u), tau=tau, proper=clock,
                   gamma=cosh(p), radial=X, azimuthal=Y, compact=Z,
                   volume=X*Y*Z, energy_error=abs(L*cosh(p)/E-1))


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, 'thick_focus', (row for r in (.5, .9, .99) for row in fall(r, events=True)))
    write(folder, 'thick_fall', (row for r in (.5, .9, .99) for row in fall(r)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
