"""Vacuum Einstein--Rosen pulse on a circle quotient. Width and asymptotic circle scale are 1."""

import argparse
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import minimize_scalar

from experiments.run import write


def fields(t, x, A):
    """Return psi, gamma, psi_t, psi_x, gamma_t, gamma_x for signed meridional x.

    x crosses the cylindrical axis without coordinate singularities for p_phi=0.
    Gamma uses a closed primitive, derivatives use the Einstein constraints.
    """
    w = 1 + 1j*t
    Z = w*w+x*x
    z = 1/np.sqrt(Z)
    psi = -A*z.real
    gt_factor = A*z**3
    pt = (1j*w*gt_factor).real
    px = x*gt_factor.real
    gamma = A*A/8*(1+(x*x-1-t*t)/np.abs(Z)-2*x*x*(1/Z**2).real)
    return psi, gamma, pt, px, 2*x*pt*px, x*(pt*pt+px*px)


def extremum(t, A):
    """Radius coordinate and compact orbit radius at the strongest contraction."""
    if not np.isfinite([t, A]).all() or A < 0:
        raise ValueError("Finite t and nonnegative amplitude required")
    u = abs(t)
    if u <= 1/sqrt(3):
        return 0., exp(-A/(1+t*t))
    return sqrt(u*u-1+2*u/sqrt(3)), exp(-A*sqrt(3*sqrt(3)/(16*u)))


def last_time(R, A):
    """Last t>=0 when R_compact <= R is possible anywhere. None if never."""
    if not np.isfinite([R, A]).all() or not 0 < R < 1 or A < 0:
        raise ValueError("Need 0 < target < 1 and A >= 0")
    h = -log(R)
    if A < h:
        return None
    if h >= .75*A:
        return sqrt(max(0., A/h-1))
    return 3*sqrt(3)/16*(A/h)**2


def trace(A, j, x0, span=(-5., 5.), step=.025):
    """Test particle initially at rest in x. Integrate H and explicit work separately."""
    def rhs(t, y):
        x, p, _, _ = y
        psi, ga, pt, px, gt, gx = fields(t, x, A)
        N2, invR2 = exp(2*(ga-psi)), exp(-2*psi)
        q2 = j*j*invR2
        H = sqrt(p*p+N2*(1+q2))
        D = N2/H
        return (p/H, -D*((gx-px)*(1+q2)-q2*px), D*j*invR2,
                D*((gt-pt)*(1+q2)-q2*pt))
    ts = np.linspace(*span, 1001)
    sol = solve_ivp(rhs, span, [x0, 0., 0., 0.], method="DOP853", t_eval=ts,
                    max_step=step, atol=1e-13, rtol=1e-11)
    if not sol.success:
        raise ArithmeticError(sol.message)
    x, p, theta, work = sol.y
    psi, ga, *_ = fields(ts, x, A)
    R, lapse = np.exp(psi), np.exp(ga-psi)
    H = np.sqrt(p*p+lapse*lapse*(1+(j/R)**2))
    return dict(t=ts, x=x, p=p, theta=theta, H=H, R=R, work=work, E_local=H/lapse)


def checks(A=4.):
    # Fourth-order centered difference on the explicit metric functions.
    for t, x in [(0., 0.), (0., .7), (.45, 1.2), (-1., .4), (1.5, 1.5), (5., 5.2)]:
        psi, g, pt, px, gt, gx = fields(t, x, A)
        gi = quad(lambda u: fields(t, u, A)[-1], 0, x, epsabs=1e-12,
                  epsrel=1e-12)[0]
        h = 1.e-4
        def diff(k, axis):
            def f(j):
                return fields(t+j*h*(axis == 0), x+j*h*(axis == 1), A)[k]
            return (f(-2)-8*f(-1)+8*f(1)-f(2))/(12*h)
        pxx = diff(3, 1)
        radial = px/x if x else pxx
        yield dict(t=t, rho=x, wave_residual=abs(diff(2, 0)-pxx-radial),
                   gamma_integral_error=abs(gi-g), gamma_t_error=abs(diff(1, 0)-gt),
                   gamma_x_error=abs(diff(1, 1)-gx))


def extrema():
    for t in (0., .25, .5, .58, .75, 1., 2., 4., 8., 16., 32., 64.):
        x, R = extremum(t, 4.)
        def f(y):
            return exp(fields(t, y, 4.)[0])
        opt = minimize_scalar(f, method="bounded", bounds=(0., t+4.),
                              options={"xatol": 1e-12})
        yield dict(t=t, rho_min=x, min_R=R, axis_R=f(0.), abs_error=abs(opt.fun-R))


def probes():
    for A in (1., 4.):
        for x0 in (0., .5, 2.):
            for j in (0., .1):
                d = trace(A, j, x0)
                E, R, H = d["E_local"], d["R"], d["H"]
                yield dict(A=A, j=j, x0=x0, x_end=d["x"][-1], min_R_sampled=min(R),
                           first_E=E[0], max_E_sampled=max(E), last_E=E[-1],
                           max_work_residual=max(abs(H-H[0]-d["work"]))/max(H))


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, "pulse_field", checks())
    write(folder, "pulse_min", extrema())
    write(folder, "pulse_probes", probes())
    write(folder, "pulse_duration", (dict(A=A, target=r, last_t=last_time(r, A))
          for A in (1., log(20.), 4.) for r in (.5, .2, .1, .05, .02, .01)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
