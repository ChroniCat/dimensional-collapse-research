"""An exact Einstein-Maxwell control for M4. Units G=c=m=B=1, neutral probes."""

import argparse
from math import hypot, isfinite, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from experiments.run import write


def H(rho):
    return 1 + rho*rho/4


def target_rho(radius):
    """Outer branch only, starting at the largest axial orbit (rho=2)."""
    if not 0 < radius < 1:
        raise ValueError("Require 0 < target radius < 1")
    return 2*(1+sqrt(1-radius**2))/radius


def potential2(rho, j):
    h = H(rho)
    return h*h * (1 + (j*h/rho)**2)


def threshold(radius, j):
    """Minimum local radial momentum at rho=2 to touch the target."""
    return sqrt((potential2(target_rho(radius), j)-potential2(2., j))/4)


def outer_root(p, j):
    """Analytic energy equation solved by a scalar bracketed root search."""
    if p <= 0 or not (isfinite(p) and isfinite(j)):
        raise ValueError("Require finite momenta and p > 0")
    limit = 4*(1+p*p+j*j)
    hi = 2*sqrt(sqrt(limit)-1)   # exact for J=0, upper bound otherwise
    if j == 0:
        return hi
    return brentq(lambda x: potential2(x, j)-limit, 2, hi+1, xtol=1.e-13)


def _geodesic(tau, state):
    # Only Christoffel symbols, without imposing E, Pz or J conservation.
    _, rho, _, _, ut, ur, uz, uphi = state
    h = rho/(2*H(rho))
    k = 1/rho-h
    ar = -h*(ut*ut+ur*ur-uz*uz) + (rho/H(rho)**2)**2 * k*uphi**2
    return ut, ur, uz, uphi, -2*h*ur*ut, ar, -2*h*ur*uz, -2*k*ur*uphi


def trace(p, j, pz=0., *, rtol=2.e-12):
    """Integrate to the first exterior turn. p and pz are local initial momenta."""
    if not all(map(isfinite, (p, j, pz, rtol))) or p <= 0 or rtol <= 0:
        raise ValueError("Require finite inputs, p > 0 and rtol > 0")

    def stop(tau, state):
        return state[5]

    stop.terminal = True
    stop.direction = -1
    initial = (0., 2., 0., 0., hypot(1., p, pz, j)/2, p/2, pz/2, j)
    # On the outer branch (d/d rho) V^2 >= 4. This gives a conservative
    # proper-time cap without using the predicted turning point as an event.
    hmax = 2*hypot(1., p, j)
    cap = 2*hmax**2*sqrt(2*sqrt(hmax))
    sol = solve_ivp(_geodesic, (0., cap), initial, method="DOP853",
                    rtol=rtol, atol=rtol/100, events=stop)
    if not sol.success or not sol.t_events[0].size:
        raise ArithmeticError("No resolved turning event: " + sol.message)
    return sol


def case(radius, p, j, pz=0.):
    target = target_rho(radius)
    cut = threshold(radius, j)
    pred = outer_root(p, j)
    sol = trace(p, j, pz)
    _, rho, _, _, ut, ur, uz, uphi = sol.y
    h = H(rho)
    E, P, J = h*h*ut, h*h*uz, (rho/h)**2*uphi
    mass = h*h*(ut**2-ur**2-uz**2) - (rho/h*uphi)**2

    def classify(ratio):
        if abs(ratio-1) < 1.e-8:
            return "touch_band"
        return "cross" if ratio > 1 else "turn_before"

    return dict(target_R=radius, j=j, pz_local=pz, p_local=p, p_threshold=cut,
                prediction=classify(p/cut), observed=classify(rho[-1]/target),
                rho_turn=rho[-1], R_turn=rho[-1]/h[-1], tau_turn=sol.t[-1],
                rho_rel_error=abs(rho[-1]/pred-1), E_rel_error=max(abs(E/E[0]-1)),
                P_abs_error=max(abs(P-2*pz)), J_abs_error=max(abs(J-j)),
                mass2_abs_error=max(abs(mass-1)))


def field_check(rho):
    """Numerically compare the mixed Einstein tensor to the Maxwell source."""
    # Proper radial coordinate ds=H d rho. Warp log derivatives in t,z,phi.
    def rates(x):
        a = x/(2*H(x))
        return np.array([a, a, 1/x-a])/H(x)

    b = rates(rho)
    h = 1.e-20
    db = np.imag(rates(rho+1j*h))/(h*H(rho))
    ric = np.r_[-db-b*b.sum(), -np.sum(db+b*b)]   # order t,z,phi,rho
    einstein = ric - ric.sum()/2
    source = np.array([-1., -1., 1., 1.])/H(rho)**4
    return dict(rho=rho, R=rho/H(rho), eight_pi_density=-source[0],
                trace_abs=abs(ric.sum()), max_relative_residual=max(abs(einstein/source-1)))


def rows():
    yield case(.05, 1., 0.)
    yield case(.05, 1., .1)
    for radius in (.8, .5, .05):
        for j in (0., .1):
            p = threshold(radius, j)
            for factor in (.999, 1., 1.001):
                yield case(radius, p*factor, j)


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, "melvin_turns", rows())
    write(folder, "melvin_field", (field_check(x) for x in (.25, .5, 1., 2., 4., 8., 20., 80.)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
