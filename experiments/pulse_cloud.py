"""Join M2's cold labelled cloud to the M4 vacuum pulse as noninteracting tracers."""

import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from experiments.m2 import ball, SEED
from experiments.pulse import fields
from experiments.run import write

START = -5.
TIMES = np.linspace(START, 5., 201)


def distance(t, x, A, order=32):
    """Proper radial length along a fixed time slice from the regular axis."""
    z, w = np.polynomial.legendre.leggauss(order)
    y = np.asarray(x)[..., None]*(z+1)*.5
    psi, ga, *_ = fields(np.asarray(t)[..., None], y, A)
    return np.abs(x)*.5*np.sum(np.exp(ga-psi)*w, axis=-1)


def launch(n, A):
    """D is a proper transverse radius; height is local proper arc to theta=0."""
    z, tags = ball(n, SEED, "cold")
    D0 = np.hypot(z[:, 0]+5, z[:, 1])
    azimuth = np.arctan2(z[:, 1], z[:, 0]+5)
    # dD/dx = N >= 1 for this choice of polarization. Vectorized Newton iteration.
    x = D0.copy()
    for _ in range(5):
        psi, ga, *_ = fields(START, x, A)
        x -= (distance(START, x, A)-D0)/np.exp(ga-psi)
    if max(abs(distance(START, x, A)-D0)) > 1e-10:
        raise ArithmeticError("Initial radial chart inversion failed")
    angle = z[:, 2]/np.exp(fields(START, x, A)[0])
    if max(abs(angle)) >= np.pi:
        raise ValueError("Initial cloud exceeds a half circle")
    return x, azimuth, angle, tags


def cloud(n=512, A=4., step=.025):
    x0, phi, theta, tags = launch(n, A)

    def rhs(t, state):
        x, p = state.reshape(2, n)
        psi, ga, _, px, _, gx = fields(t, x, A)
        N = np.exp(ga-psi)
        H = np.hypot(N, p)
        return np.r_[p/H, -N*N*(gx-px)/H]

    sol = solve_ivp(rhs, (START, TIMES[-1]), np.r_[x0, np.zeros(n)], method="DOP853",
                    rtol=1e-11, atol=1e-13, max_step=step, t_eval=TIMES)
    if not sol.success:
        raise ArithmeticError(sol.message)
    x, p = sol.y[:n].T, sol.y[n:].T
    psi, ga, *_ = fields(TIMES[:, None], x, A)
    R, N = np.exp(psi), np.exp(ga-psi)
    D = np.stack([distance(t, xx, A) for t, xx in zip(TIMES, x)])*np.sign(x)
    return dict(t=TIMES.copy(), x=x, p=p, D=D, R=R, arc=R*theta, phi=phi, tags=tags,
                E=np.hypot(1., p/N))


def summary(d):
    for k, t in enumerate(d["t"]):
        rms = np.sqrt(np.mean(d["D"][k]**2)/2)
        height = np.sqrt(np.mean(d["arc"][k]**2))
        yield dict(t=t, R_min=min(d["R"][k]), R_max=max(d["R"][k]),
                   inside=int(np.sum(d["R"][k] <= .05)), negative_x=int(sum(d["x"][k] < 0)),
                   rms_plane=rms, rms_arc=height, ratio=height/rms, mean_E=d["E"][k].mean())


def snapshots(d):
    for i in (0, 100, 200):
        X = d["D"][i]*np.cos(d["phi"])
        for k in range(len(X)):
            yield dict(t=d["t"][i], id=k, layer=d["tags"][k],
                       transverse=X[k], transverse_y=d["D"][i, k]*np.sin(d["phi"][k]), arc=d["arc"][i, k])


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    d = cloud()
    write(folder, "pulse_cloud", summary(d))
    write(folder, "pulse_cloud_points", snapshots(d))
    rows = []
    for n in (128, 256, 512, 1024):
        packet = d if n == 512 else cloud(n)
        series = list(summary(packet))
        for idx in (0, 90, 100, 110, 200):
            rows.append(dict(n=n, **series[idx]))
    write(folder, "pulse_cloud_resolution", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
