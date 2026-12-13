"""Paired local momenta on the same exact cylindrical pulse as the cold cloud."""

import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.stats import qmc

from experiments.pulse import fields
from experiments.pulse_cloud import launch, distance, TIMES, START
from experiments.m2 import SEED
from experiments.run import write


def prepare(n, A, swirl, spread):
    """Two streams at each seed. A uniform spread of local compact momenta."""
    r, phi, z, tag = launch(n, A)
    speed = qmc.Sobol(4, scramble=True, seed=SEED).random_base2(n.bit_length()-1)[:, 3]
    psi = fields(START, r, A)[0]
    signed = lambda p: np.r_[p, -p]
    repeat = lambda p: np.tile(p, 2)
    x, y = np.cos(phi), np.sin(phi)
    p = swirl*np.exp(-psi)
    J = signed(spread*speed*np.exp(psi))
    state = np.array([repeat(r*x), repeat(r*y), signed(-p*y), signed(p*x),
                      repeat(z), np.zeros(2*n)])
    return state, J, repeat(tag)


def equations(t, state, J, A):
    """Cartesian Hamilton equations and explicit work, regular also at the axis."""
    x, y, px, py, z, work = state
    r = np.hypot(x, y)
    ri = np.divide(1., r, out=np.zeros_like(r), where=r > 0)
    psi, ga, pt, pr, gt, gr = fields(t, r, A)
    ell = x*py-y*px
    tan = ell*ri
    N2, invR2 = np.exp(2*(ga-psi)), np.exp(-2*psi)
    q2 = J**2*invR2
    m = np.expm1(2*ga)
    H = np.sqrt(px**2+py**2 + m*tan**2 + N2*(1+q2))
    def force(dg, dp):
        return (m+1)*dg*tan**2 + N2*((dg-dp)*(1+q2)-q2*dp)
    radial = (force(gr, pr)-m*ri*tan**2)*ri
    rot = m*ri*tan
    rhs = np.array([px-rot*y, py+rot*x, -rot*py-radial*x, rot*px-radial*y,
                    N2*J*invR2, force(gt, pt)])/H
    return rhs, H, ell, np.exp(psi), H/np.sqrt(N2)


def stream(n=512, A=4., swirl=.01, spread=.001, step=.04, times=TIMES):
    state, J, tags = prepare(n, A, swirl, spread)
    def rhs(t, y):
        return equations(t, y.reshape(state.shape), J, A)[0].ravel()
    sol = solve_ivp(rhs, (START, times[-1]), state.ravel(), t_eval=times,
                    method='DOP853', rtol=1e-11, atol=1e-13, max_step=step)
    if not sol.success:
        raise ArithmeticError(sol.message)
    traj = sol.y.reshape(*state.shape, -1).transpose(0, 2, 1)
    x, y, px, py, angle, work = traj
    _, H, ell, R, E = equations(sol.t[:, None], traj, J, A)
    r = np.hypot(x, y)
    D = np.stack([distance(t, row, A) for t, row in zip(sol.t, r)])
    return dict(t=sol.t, x=x, y=y, D=D, angle=angle, R=R, E=E, tags=tags,
                J=J, ell=ell, work=work, H=H)


def summarize(d):
    initial = d["angle"][0]
    for k, t in enumerate(d["t"]):
        z, R, D = (d[field][k] for field in ("angle", "R", "D"))
        rms = lambda x: np.sqrt(np.mean(x*x))
        dz = z-initial
        arc = R*np.angle(np.exp(1j*z))
        plane = rms(D)/np.sqrt(2)
        outer, inner = (arc[d["tags"] == h] for h in (2, 0))
        # Probability an outer-shell point has larger |arc| than an inner point.
        rank = np.mean(np.abs(outer[:, None]) > np.abs(inner))
        yield dict(t=t, ratio=rms(arc)/plane, plane=plane, arc=rms(arc),
                   lifted_arc=rms(R*z), turns=rms(dz)/(2*np.pi),
                   full_turn=np.mean(abs(dz) >= 2*np.pi), phase=np.abs(np.mean(np.exp(1j*dz))),
                   rank=rank, mean_E=np.mean(d["E"][k]), inside=np.mean(R <= .05))


def audit(d):
    H, L = d["H"], d["ell"]
    return dict(L_drift=np.max(abs(L-L[0])),
                work_residual=np.max(abs(H-H[0]-d["work"]))/np.max(H))


def axis_shift(J, A=4., end=0.):
    """Angular displacement for constant J, or derivative at J=0 if J is None."""
    def f(t):
        a = np.exp(A/(1+t*t))
        return a**3 if J is None else J*a**3/np.hypot(1., J*a)
    return quad(f, START, end, epsabs=1e-11, epsrel=1e-12)[0]


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    rows, series = [], []
    specs = [(512, v, j, .04) for v, j in [(0., 0.), (.01, 0.), (0., .001),
             (.01, 1e-5), (.01, 1e-4), (.01, .001), (.01, .01)]]
    specs += [(n, .01, .001, step) for n, step in [(128, .04), (256, .04),
              (1024, .04), (512, .02)]]
    for n, v, j, step in specs:
        detailed = n == 512 and step == .04 and v == .01 and j == .001
        d = stream(n, 4., v, j, step, TIMES if detailed else TIMES[[0, 90, 100, 110, 200]])
        checks = audit(d)
        for row in summarize(d):
            if detailed:
                series.append(row)
            if row['t'] in (-5., -.5, 0., .5, 5.):
                rows.append(dict(seeds=n, swirl=v, spread=j, step=step, **row, **checks))
    write(folder, "warm_scan", rows)
    write(folder, "warm_history", series)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
