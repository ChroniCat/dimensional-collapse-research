"""Independent proper-time integration for a translating tanh profile (m=c=1)."""

from math import exp, hypot

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def sample(times, x0, p0, b, j, r, v, L):
    """Return rows (t, x, y, unwrapped theta, dx/dtau) at laboratory times."""
    times = np.asarray(times, dtype=float)
    if (times.ndim != 1 or times.size == 0 or not np.isfinite(times).all()
            or times[0] != 0 or np.any(np.diff(times) <= 0)):
        raise ValueError("times must start at 0 and increase strictly")
    if not np.isfinite([x0, p0, b, j, r, v, L]).all() or r <= 0 or L <= 0:
        raise ValueError("use finite parameters with r, L > 0")

    def geometry(t, x):
        # Stable logistic form of (1 - tanh(s))/2, even far into the tails.
        s = (x - v * t) / L
        q = exp(-2 * abs(s))
        R = (r + q if s >= 0 else 1 + r * q) / (1 + q)
        Rx = -2 * (1 - r) * q / (L * (1 + q)**2)
        return R, -v * Rx, Rx

    def geodesic(tau, state):
        t, x, y, theta, ut, ux, uy, w = state
        R, Rt, Rx = geometry(t, x)
        # Gamma^t_θθ = R Rt, Gamma^x_θθ = -R Rx, Gamma^θ_aθ = R_a/R.
        return (ut, ux, uy, w, -R * Rt * w**2, R * Rx * w**2, 0.,
                -2 * w * (Rt * ut + Rx * ux) / R)

    R0 = geometry(0., x0)[0]
    ut0 = hypot(1., p0, b, j / R0)
    initial = (0., x0, 0., 0., ut0, p0, b, j / R0**2)
    if times.size == 1:
        return np.array([[0., x0, 0., 0., p0]])

    def reached_end(tau, state):
        return state[0] - times[-1]

    # A future-directed timelike worldline has dt/dtau >= 1.
    reached_end.terminal = True
    sol = solve_ivp(
        geodesic, (0., times[-1]), initial, method="DOP853",
        rtol=2e-13, atol=2e-14, dense_output=True,
        events=reached_end, max_step=0.25 * L / (ut0 + abs(p0)),
    )
    if not sol.success:
        raise RuntimeError(sol.message)

    # Invert t(tau) using the dense numerical solution, without a conserved
    # momentum or a Hamiltonian supplying any of the evolved velocities.
    proper = [0.]
    for t in times[1:-1]:
        i = np.searchsorted(sol.y[0], t)
        if i == sol.t.size:  # within rounding of the final event
            proper.append(sol.t[-1])
            continue
        proper.append(brentq(lambda tau: sol.sol(tau)[0] - t,
                             sol.t[i-1], sol.t[i], xtol=1e-14))
    proper.append(sol.t[-1])
    return sol.sol(proper)[[0, 1, 2, 3, 5]].T
