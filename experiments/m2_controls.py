"""Causal controls for a finite-time observable. A switch is external work, not free evolution."""

import argparse
from pathlib import Path

import numpy as np

from experiments.m2 import WALL, ball, diagnostics, WIDTH, TIMES, SEED, COUPLINGS
from experiments.run import write
from solver.ensemble import simulate
from solver.scattering import predict
from solver.dynamics import Initial


def stage(z, early, late, split=4., end=36., dt=.025):
    """Restart in a translated chart so that xi, including its original phase, is continuous."""
    if not 0 < split < end:
        raise ValueError("Split must lie inside run")
    a = simulate(z, [0., split], wall=WALL, g=early, sigma=WIDTH, dt=dt)
    new = np.column_stack([a[k][-1] for k in ("x", "y", "theta", "px", "py", "j")])
    new[:, 0] -= WALL.v*split
    b = simulate(new, np.linspace(0, end-split, 321), wall=WALL, g=late, sigma=WIDTH, dt=dt)
    jump = b["U"][0]-a["U"][-1]
    balance = b["H"][-1]-a["H"][0]-a["work"][-1]-jump-b["work"][-1]
    return b, dict(R_switch_min=min(a["R"][-1]), R_switch_max=max(a["R"][-1]),
                   jump_per_particle=jump/len(z), balance_per_particle=abs(balance)/len(z))


def switch_cases():
    for p in ("symmetric", "aligned"):
        z, _ = ball(128, SEED, p)
        for g in (-.02, .02):
            for first, last in ((g, 0.), (0., g), (g, g)):
                b, diag = stage(z, first, last)
                xi = b["x"][-1]-WALL.v*b["t"][-1]
                yield dict(profile=p, early=first, late=last,
                           deep=int(sum(xi>=4)), **diag)


def flat_cases():
    for p in ("symmetric", "aligned", "cold"):
        z, _ = ball(128, SEED, p)
        for g in COUPLINGS:
            d = simulate(z, TIMES, wall=None, g=g, dt=.025, sigma=WIDTH)
            yield dict(profile=p, g=g, std_y0=np.std(z[:, 1]), std_y36=np.std(d["y"][-1]),
                       mean_abs_dJ=np.mean(abs(d["j"][-1]-z[:, 5])), **diagnostics(d))


def false_positives():
    z, tags = ball(1024)
    for idx, (x, y, angle, px, py, j) in enumerate(z):
        out = predict(WALL, Initial(x=x, y=y, theta=angle, px=px, py=py, j=j))
        if out.outcome == "reflect" and out.turn_xi >= 4.:
            yield dict(id=idx, tag=int(tags[idx]), j=j, turn_xi=out.turn_xi,
                       turn_R=out.turn_R)


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, "m2_shallow_returns", false_positives())
    write(folder, "m2_switch", switch_cases())
    write(folder, "m2_flat", flat_cases())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
