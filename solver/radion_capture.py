"""Autonomous homogeneous capture in the specified 2+1D Casimir radion EFT.

No externally prescribed radius or friction. The expanding Friedmann branch
has h=sqrt(v^2+U), u'=v, v'=-2hv-U'/2 and h'=-2v^2.
Numerical event locations are evidence, not interval enclosures. The analytic
compact-sublevel theorem is in theory/M2-sustained-effective-phase.md.
"""
from math import exp, log, sqrt

import numpy as np
from scipy.integrate import solve_ivp

from solver.casimir_stabilization import CasimirModel


def rhs(model):
    def evaluate(t, y):
        u, v = y[:2]
        U, Up, _ = model.potential(u)
        if U < -1e-16:
            raise ArithmeticError('Nonnegative potential evaluated negative')
        h = sqrt(v*v+max(0., U))
        if len(y) == 2:
            return [v, -2*h*v-Up/2]
        # log(a_E), dimensionless 4D proper time, and dissipated energy.
        return [v, -2*h*v-Up/2, h, exp(-u), 4*h*v*v]
    return evaluate


def integrate(model=None, initial_radius_ratio=100., initial_velocity=-100.,
              end_time=2000., rtol=2e-10, atol=2e-12, method='DOP853'):
    model = model or CasimirModel()
    u0 = log(initial_radius_ratio)
    U0 = model.potential(u0)[0]
    e0 = initial_velocity**2+U0
    cap_u = log(1.05)
    cap_energy = min(model.barrier_height, model.potential(cap_u)[0])

    def barrier_capture(t, y):
        return y[1]**2+model.potential(y[0])[0]-model.barrier_height

    def tight_capture(t, y):
        return y[1]**2+model.potential(y[0])[0]-cap_energy

    barrier_capture.direction = tight_capture.direction = -1
    sol = solve_ivp(rhs(model), (0., end_time), [u0, initial_velocity, 0., 0., 0.],
                    rtol=rtol, atol=atol, method=method, dense_output=True,
                    events=(barrier_capture, tight_capture))
    if not sol.success:
        raise RuntimeError(sol.message)
    gates = []
    for index, label in enumerate(('barrier', 'radius_1.05')):
        threshold = model.barrier_height if index == 0 else cap_energy
        if u0 < model.barrier_u and e0 < threshold:
            gates.append(dict(gate=label,time=0.,u=u0,velocity=initial_velocity,
                              threshold=threshold,origin='initial strict sublevel'))
        for t, y in zip(sol.t_events[index], sol.y_events[index]):
            if y[0] < model.barrier_u:
                gates.append(dict(gate=label, time=float(t), u=float(y[0]),
                                  velocity=float(y[1]),
                                  threshold=threshold,origin='numerical equality event'))
    return dict(solution=sol, model=model, initial_energy=e0, gates=gates,
                cap_energy=cap_energy, captured=bool(gates),
                initial_velocity=initial_velocity, initial_radius_ratio=initial_radius_ratio)


def separatrix(model=None, side=1, displacement=1e-6, initial_radius_ratio=100.,
               rtol=2e-10, atol=2e-12):
    """Trace each stable saddle branch backwards to the specified initial radius.

    Local tangent initial data have O(displacement^2) truncation. Varying that
    displacement supplies a convergence control, not a rigorous interval proof.
    side=+1 gives weak-inward-velocity threshold; side=-1 gives overshoot threshold.
    """
    model = model or CasimirModel()
    if side not in (-1, 1) or not 0 < displacement < .01:
        raise ValueError('side must be +/-1 and displacement in (0,.01)')
    ub, eb = model.barrier_u, model.barrier_height
    upp = model.potential(ub)[2]
    lam = -sqrt(eb)-sqrt(eb-upp/2)
    du = side*displacement
    target = log(initial_radius_ratio)

    def reach_initial(t, y):
        return y[0]-target
    reach_initial.terminal = True
    sol = solve_ivp(rhs(model), (0., -30000.), [ub+du, lam*du],
                    rtol=rtol, atol=atol, method='DOP853', events=reach_initial)
    if not sol.success or len(sol.t_events[0]) != 1:
        raise RuntimeError('Stable branch did not reach the requested initial radius')
    y = sol.y_events[0][0]
    return dict(side=side, displacement=displacement, initial_radius_ratio=initial_radius_ratio,
                velocity_threshold=float(y[1]), backward_time=float(sol.t_events[0][0]),
                lambda_stable=lam, initial_tangent_error_order='O(displacement^2)',
                sampled_minimum_u=float(np.min(sol.y[0])))
