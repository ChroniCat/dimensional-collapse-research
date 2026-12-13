"""Rest thresholds, thin-wall diagnostics and 4D source tests for M4."""

import argparse
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from experiments.run import write
from solver.bubble import Ring, Wells


def check(label, ring, r0, rtol=1.e-11):
    mu, acc = ring.rest(r0)
    crit = ring.critical
    marginal = crit == r0
    predicted = "static" if marginal else "grow" if crit and r0 > crit else "shrink"
    sol = ring.evolve(r0, (1 if marginal else 18)*r0, rtol)
    t = np.linspace(0, sol.t[-1], 301)
    r, v = sol.sol(t)
    observed = "timeout"
    if sol.status == 1:
        observed = "grow" if r[-1] > r0 else "shrink"
    elif max(abs(r/r0-1)) < 1.e-10:
        observed = "static"
    minus, plus, diff = ring.factors(r, v, mu)
    b = mu/(2*ring.s)
    return dict(case=label, sigma=ring.sigma, L=ring.L, kappa=ring.kappa,
                delta=ring.delta, h=ring.h, lam=ring.lam,
                Rcrit=crit, R0=r0, mu=mu, acc0=acc,
                predicted=predicted, observed=observed, tau_end=t[-1], R_end=r[-1],
                min_beta_plus=min(plus), min_beta_minus=min(minus),
                angular_err=max(abs(diff/(ring.s*r)-1)),
                sign_err=max(abs((b/r+ring.h*r)/plus-1)),
                R2_err=max(abs(r*r-ring.radius_squared(r0, t)))/r0**2)


def cases():
    for L in (0., .2):
        ring = Ring(.5, L)
        for ratio in (.7, .999, 1., 1.001, 1.4):
            yield check("threshold", ring, ratio*ring.critical)
        yield check("zero_mass", ring, 1/sqrt(ring.lam))
    yield check("equal_bound", Ring(.5, .5625), .6)
    yield check("large_offset", Ring(.5, 1.), .6)
    yield check("negative_h", Ring(1.25), .4)
    yield check("weak_gravity", Ring(.5, kappa=1.e-8), .6)
    w = Wells(1.e-5, 1024.)
    ring = Ring(w.sigma0, 1.05*w.nec_bound()[0])
    yield check("small_step_estimate", ring, 1.4*ring.critical)


def offsets():
    for a in (1.e-5, 2.e-5, 1.e-3, .01, .1, log(2), log(20)):
        w = Wells(a, 1024.)
        bound, where = w.nec_bound()
        L = 1.05*bound
        ring = Ring(w.sigma0, L, w.delta, w.kappa)
        limit = ring.h**2 / ring.kappa if ring.h > 0 else None
        yield dict(a=w.a, radius_ratio=exp(-w.a), B=w.B, delta=w.delta, kappa=w.kappa,
                   sigma0=w.sigma0, width=w.width, tilt=16*w.delta/w.B,
                   q=w.kappa*w.sigma0**2/w.delta, L_endpoint=w.endpoint_bound,
                   L_NEC=bound, z_NEC=where, L_growth_upper=limit,
                   overlap=limit is not None and limit > bound,
                   L_used=L, c_theta_sq_top=w.winding_speed_sq(L),
                   width_over_inner_AdS=w.width*sqrt(w.kappa*(L+w.delta)),
                   width_times_s=w.width*ring.s, Rcrit_est=ring.critical,
                   width_over_Rcrit=w.width/ring.critical if ring.critical else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    rows = list(cases())
    write(folder, "bubble_ring", rows)
    write(folder, "bubble_wells", offsets())
    print("ring cases", len(rows), "mismatches",
          sum(r["observed"] != r["predicted"] for r in rows))
    for key in ("angular_err", "sign_err", "R2_err"):
        print(key, max(r[key] for r in rows))


if __name__ == "__main__":
    main()
