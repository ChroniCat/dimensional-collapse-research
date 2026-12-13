"""Hamiltonian evolution in coordinate time, including work from explicit time dependence."""

from dataclasses import dataclass
from math import hypot, isfinite

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Initial:
    x: float = -8.
    y: float = 0.
    px: float = 1.
    py: float = 0.
    j: float = 0.1
    theta: float = 0.

    def __post_init__(self):
        if not all(map(isfinite, vars(self).values())):
            raise ValueError("Initial state must be finite")


def energy(field, j, t, state):
    x, y, _, px, py, _ = state
    R = field(t, x, y)[0]
    return hypot(1., px, py, j / R)


def evolve(field, initial, duration, *, events=(), rtol=1e-11, max_step=None):
    """Return a dense SciPy solution. State order is x,y,theta,px,py,work."""
    if max_step is None:
        max_step = field.width / 5
    if not all(isfinite(n) and n > 0 for n in (max_step, duration, rtol)):
        raise ValueError("Require positive finite step limit, duration and tolerance")
    j = initial.j

    def rhs(t, state):
        x, y, _, px, py, _ = state
        R, Rt, Rx, Ry = field(t, x, y)
        E = hypot(1., px, py, j / R)
        if j == 0:
            return px/E, py/E, 0., 0., 0., 0.
        force = (j / R)**2 / (E * R)
        return px/E, py/E, j/(E*R**2), force*Rx, force*Ry, -force*Rt

    state0 = (initial.x, initial.y, initial.theta, initial.px, initial.py, 0.)
    sol = solve_ivp(rhs, (0., duration), state0, method="DOP853", events=events,
                    rtol=rtol, atol=rtol/100, dense_output=True, max_step=max_step)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def samples(sol, field, initial, times=None):
    """Return synchronized arrays, with E evaluated from the mass shell."""
    t = sol.t if times is None else np.asarray(times, dtype=float)
    if not np.isfinite(t).all() or np.any(t < 0) or np.any(t > sol.t[-1]):
        raise ValueError("Cannot extrapolate beyond the integration interval")
    x, y, theta, px, py, work = sol.y if times is None else sol.sol(t)
    R = np.array([field(ti, xi, yi)[0] for ti, xi, yi in zip(t, x, y)])
    E = np.sqrt(1 + px**2 + py**2 + (initial.j/R)**2)
    return dict(t=t, x=x, y=y, theta=theta, px=px, py=py, work=work, R=R, E=E)
