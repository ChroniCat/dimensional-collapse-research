"""Compare a free ball and the same bonded FCC lattice on two thick-wall falls."""
import argparse
from math import exp, sqrt
from pathlib import Path

import numpy as np

from experiments.run import write
from experiments.thick import factors
from solver import normal
from solver.falling_material import integrate, anchors, path, curvature, tide, coefficients

MAIN = (0, 1, 2, 20)
STEP = .0005
DP = .0025


def cases():
    for omega in MAIN:
        for rate in (1., 2., .5):
            yield omega, rate, "main", {}
    for omega in (.5, 3., 5., 10.):
        yield omega, 1., "sweep", {}
    yield 2., 1., "contact", dict(contact_only=True)
    yield 2., 1., "unloaded", dict(unloaded=True)
    for rate in (1., .5):
        yield 2., rate, "kick", dict(kick=.01)
        yield 2., rate, "rotate", dict(rotation=np.pi/8)


def tidal_rows(background):
    sol, last = path(background=background)
    for row in anchors(background=background):
        p = row["p"]
        q, u, t, x, P, tau = sol(p)
        K = tide(q, u, p, background)
        R, grad = curvature(q, u, p, tau, background)
        z = 1/sqrt(1+exp(2*q))
        if background == "thick":
            y, n, f, T, U, g = factors(z)
            trace = exp(2*u)*(-2*U+sqrt(n*f*T)*g)
        else:
            W, W1, W2, beta, m2 = normal.potential(z)
            J, v, *_ = coefficients(q, u, background)
            kinetic = 2*(normal.ORTHO*v*J*np.sinh(p)/normal.CIRCLE)**2
            trace = exp(2*u)*(2*W+.5*normal.CIRCLE*W1)-kinetic
        yield dict(background=background, p=p, proper=t, radius=exp(u),
                   gamma=np.cosh(p), kx=K[0], ky=K[1], kz=K[2], ricci_trace=trace,
                   trace_error=abs(K.sum()-trace),
                   curvature_max=np.max(abs(R)), gradient_max=np.max(abs(grad)),
                   tensor_error=np.max(abs(np.diag(K)+R[0, 1:, 0, 1:])))


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    records, tides = [], []
    for bg in ("thick", "normal"):
        prefix = "falling_" if bg == "thick" else "falling_normal_"
        history, snapshots, bonds = [], [], []
        ref = anchors(background=bg)
        focus = np.argmin([abs(row["radial"]) for row in ref])
        tides.extend(tidal_rows(bg))
        for omega, rate, control, flags in cases():
            step, dp = rate*STEP, rate*DP
            net, frames, diag = integrate(omega, step, dp, background=bg, **flags)
            last, hit = frames[-1], frames[focus]
            breaks = diag.pop("broken_at")
            free_error = None
            if omega == 0:
                free_error = max(np.max(abs(f["q"]-net.q0*np.array(
                    [r["radial"], r["azimuthal"], r["compact"]])))
                    for f, r in zip(frames, ref))
            records.append(dict(background=bg, omega=omega, control=control, step=step, dp=dp,
                                focus_x=hit["radial"], focus_y=hit["azimuthal"],
                                focus_z=hit["compact"], broken_focus=hit["broken"],
                                end_x=last["radial"], end_y=last["azimuthal"],
                                end_z=last["compact"], broken=last["broken"],
                                largest=last["largest"], components=last["components"],
                                free_error=free_error, **diag))
            if control != "main" or rate != 1.:
                continue
            if not bonds:
                bonds = [dict(i=i, j=j) for i, j in zip(net.i[net.bonds], net.j[net.bonds])]
            if omega:
                for pair, clock in zip(bonds, breaks[net.bonds]):
                    pair["break_"+str(omega)] = clock if np.isfinite(clock) else None
            for frame in frames:
                history.append(dict(omega=omega, **{k: v for k, v in frame.items()
                                                   if k not in ("q", "live")}))
            for stage, frame in (("start", frames[0]), ("focus", hit), ("end", last)):
                for i, (x, y, z) in enumerate(frame["q"]):
                    snapshots.append(dict(omega=omega, stage=stage, node=i,
                                          layer=net.layers[i], x=x, y=y, z=z))
        write(folder, prefix+"bonds", bonds)
        write(folder, prefix+"history", history)
        write(folder, prefix+"snapshots", snapshots)
        print(bg, "material comparison complete", flush=True)
    write(folder, "falling_tides", tides)
    write(folder, "falling_summary", records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
