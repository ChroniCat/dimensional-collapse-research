"""Reproduce the M1 tables and figure from the repository root."""

import argparse
import csv
from math import hypot, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from solver.dynamics import Initial, evolve, samples
from solver.geometry import Disk, Plane, Uniform
from solver.scattering import detector_px, observe, predict
from validation.affine import sample as affine_sample
from validation.flight import plane_time


def write(folder, name, rows):
    rows = list(rows)
    with (folder / (name + ".csv")).open("w", newline="", encoding="utf-8") as fp:
        out = csv.DictWriter(fp, fieldnames=rows[0].keys(), lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow({k: format(v, ".13g") if isinstance(v, float) else v
                          for k, v in row.items()})


def plane_case(v, j, *, duration=400., py=0., r=.05):
    i, w = Initial(j=j, py=py), Plane(v, r)
    pred = predict(w, i)
    observed, sol = observe(w, i, duration=duration)
    row = dict(v=v, j=j, py=py, r=r, prediction=pred.outcome, observed=observed,
               D=pred.margin, critical_v=pred.critical_v, t_end=None, turn_R=None,
               turn_error=None, px_end=None, px_error=None, time_error=None, dE=None, drift=None)
    if sol is None:
        return row
    a = samples(sol, w, i)
    E, p = a["E"], a["px"]
    C = E-v*p
    row.update(t_end=sol.t[-1], px_end=p[-1], dE=E[-1]-E[0],
               drift=max(abs(C/C[0]-1)))
    if len(sol.t_events[0]):
        R = w(sol.t_events[0][0], *sol.y_events[0][0, :2])[0]
        row.update(turn_R=R, turn_error=abs(R-pred.turn_R) if pred.turn_R else None)
    if observed == pred.outcome and observed in ("transmit", "reflect"):
        target = pred.out_px if observed == "reflect" else detector_px(w, i, 10.)
        row["px_error"] = abs(p[-1]-target)
        row["time_error"] = abs(sol.t[-1]-plane_time(v, j, r=r, py=py))
    return row


def coordinate_checks():
    for v, j, py in [(0., .1, 0.), (-.6, .1, 0.), (.2, -.015, .35),
                     (-.45, .1, .2), (0., .02, -.3), (-.8, 0., .4)]:
        w, i = Plane(v), Initial(j=j, py=py)
        times = np.linspace(0, 40, 201)
        d = samples(evolve(w, i, 40.), w, i, times)
        alt = affine_sample(times, i.x, i.px, py, j, w.r, w.v, w.width)
        keys = ("t", "x", "y", "theta", "px")
        err = abs(alt - np.column_stack([d[k] for k in keys])).max(axis=0)
        yield dict(v=v, j=j, py=py, **dict(zip(keys, err)))


def refinement():
    # Deliberately loose tolerance exposes the effect of the step cap.
    w, i = Plane(-.6), Initial()
    target = detector_px(w, i, 10.)
    for h in (1., .5, .25, .125, .0625):
        label, sol = observe(w, i, rtol=1e-5, max_step=h)
        yield dict(step_cap=h, steps=sol.t.size-1, observed=label,
                   px_error=abs(sol.y[3, -1]-target))


def uniform_checks():
    w = Uniform()
    for j in (0., .02, .1, -.5):
        i = Initial(py=.3, j=j)
        d = samples(evolve(w, i, 16.), w, i)
        def integrand(t, angle):
            R = w(t, 0, 0)[0]
            E = hypot(1., i.px, i.py, j/R)
            return (j/R**2 if angle else 1.) / E
        I, angle = (quad(integrand, 0, 16, args=(a,), epsabs=1e-12, epsrel=1e-12)[0]
                    for a in (False, True))
        residual = d["E"]-d["E"][0]-d["work"]
        yield dict(j=j, dE=d["E"][-1]-d["E"][0], work_error=max(abs(residual)),
                   xy_error=hypot(d["x"][-1]-i.x-i.px*I, d["y"][-1]-i.py*I),
                   theta_error=abs(d["theta"][-1]-angle))


def disk_cases():
    w = Disk()
    for px, py, j in [(0., 0., z) for z in (0., .02, .0375, .0376, .05)] + [
            (0., .25, .03), (0., .25, .05), (-1., .4, .02), (-.5, .25, .07)]:
        i = Initial(x=14., px=px, py=py, j=j)
        def inner(t, z):
            return hypot(z[0], z[1])-w.a-w.u*t+w.width
        def turn(t, z):
            x, y, _, p, b, _ = z
            E = hypot(1., p, b, j/w(t, x, y)[0])
            return x*p+y*b-w.u*E*hypot(x, y)
        inner.direction, turn.direction = -1, 1
        sol = evolve(w, i, 80., events=(inner, turn))
        times = np.unique(np.concatenate((sol.t, *sol.t_events)))
        d = samples(sol, w, i, times)
        x, y, p, b, R, E = (d[k] for k in ("x", "y", "px", "py", "R", "E"))
        rho = np.hypot(x, y)
        C = E-w.u*(x*p+y*b)/rho
        lower = abs(j)/sqrt(C[0]**2/(1-w.u**2)-1)
        ell = x*b-y*p
        tin, tturn = (a[0] if a.size else None for a in sol.t_events)
        outcome = "entered" if tin is not None else (
            "turned_outside" if tturn is not None else "unresolved")
        yield dict(px=px, py=py, j=j, observation=outcome, entry_t=tin, turn_t=tturn,
                   R_min=min(R), R_bound=lower, C_drop=C[0]-C[-1],
                   C_max_rise=max(0., max(np.diff(C))), ell_error=max(abs(ell-ell[0])),
                   work_error=max(abs(E-E[0]-d["work"])))


def null_integrals():
    # lambda=t, x=t. The infinite line is integrated in s=(1-v)t.
    for v in (-.6, 0., .6):
        w = Plane(v)
        def curvature(s):
            R, _, Rx, _ = w(0., s, 0.)
            Rxx = -2*np.tanh(s/w.width)*Rx/w.width
            return -Rxx/R
        def squared(s):
            R, _, Rx, _ = w(0., s, 0.)
            return -(Rx/R)**2
        a, b = ((1-v)*quad(f, -np.inf, np.inf, epsabs=1e-12, epsrel=1e-12)[0]
                for f in (curvature, squared))
        yield dict(v=v, int_Ric_kk=a, negative_square=b, abs_diff=abs(a-b))


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, "examples", (plane_case(v, j) for v, j in [
        (0., 0.), (0., .02), (0., .10), (0., .50), (-.45, .1), (-.6, .1), (.6, .5)]))
    vc = predict(Plane(), Initial()).critical_v
    for name, horizon in [("critical", 100.), ("critical_long", 3200.)]:
        write(folder, name, (plane_case(vc+delta, .1, duration=horizon)
              for delta in (-1e-4, -1e-6, 0., 1e-6, 1e-4)))
    for name, experiment in [("affine", coordinate_checks), ("convergence", refinement),
                             ("uniform", uniform_checks), ("disk", disk_cases),
                             ("null", null_integrals)]:
        write(folder, name, experiment())
    grid = [plane_case(k/20, n/100) for k in range(-16, 13, 2) for n in range(19)]
    write(folder, "scan", grid)
    from experiments.figure import plot
    plot(folder)
    matched = sum(row["prediction"] == row["observed"] for row in grid)
    print(f"Plane scan: {matched}/{len(grid)} match. See {folder}/scan.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
