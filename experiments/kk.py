"""Reproduce M3 mode occupations, error checks and compact tower energies."""

import argparse
from math import asinh, exp, fsum, pi, sqrt
from pathlib import Path

from experiments.run import write
from solver.kk import (Mode, exact_occupation, integrate, occupation_interval,
                       ramp_area_bounds, ramp_tail)


def modes():
    for profile in ("pulse", "ramp", "axis"):
        S = 96. if profile == "axis" else 18.
        for T in ((1.,) if profile == "axis" else (.25, 1., 4.)):
            for n in range(5):
                m = Mode(profile, 4., T, 1., n)
                beta, drift = integrate(m, S)
                exact = None if profile == "axis" else exact_occupation(m)
                bound = m.tail_bound(S)
                lower, upper = occupation_interval(beta, bound)
                yield dict(profile=profile, A=m.A, T=T, M=m.M, n=n,
                           peak_gap=m.omega(m.r)/m.r,
                           out_gap=m.omega(m.out_radius)/m.out_radius,
                           occupation=beta**2, beta_abs=beta, wronskian_error=drift,
                           exact_occupation=exact, tail_squeeze_bound=bound,
                           S=S, lower_tail_only=lower, upper_tail_only=upper)


def checks():
    for profile in ("pulse", "ramp", "axis"):
        for n in (0, 1):
            m = Mode(profile, 4., 1., 1., n)
            windows = (24., 48., 96.) if profile == "axis" else (8., 12., 18.)
            exact = None if profile == "axis" else sqrt(exact_occupation(m))
            for S in windows:
                ref, ref_drift = integrate(m, S, rtol=1e-12, canonical=True)
                for rtol in (1e-6, 1e-9, 1e-12):
                    beta, drift = integrate(m, S, rtol)
                    yield dict(profile=profile, A=m.A, T=m.T, M=m.M, n=n,
                               S=S, rtol=rtol, beta_abs=beta, wronskian_error=drift,
                               canonical_beta_abs=ref, canonical_wronskian_error=ref_drift,
                               formulation_diff=abs(beta-ref), exact_beta_abs=exact,
                               tail_squeeze_bound=m.tail_bound(S),
                               squeeze_diff=None if exact is None else
                               abs(asinh(beta)-asinh(exact)))


def tower(N=12):
    for A in (1., 2., 4., 6., 8., 10., 12., 16., 20.):
        for label, T in (("fixed", 1.), ("slow", 1.+A/pi)):
            zero = Mode("ramp", A, T, 1., 0)
            modes_n = [Mode("ramp", A, T, 1., n) for n in range(1, N+1)]
            occ = [exact_occupation(m) for m in modes_n]
            energy = 2*fsum(m.omega(m.r)/m.r*b for m, b in zip(modes_n, occ))
            yield dict(schedule=label, A=A, T=T, M=zero.M, r=exp(-A), cutoff=N,
                       zero_occupation=exact_occupation(zero), first_occupation=occ[0],
                       kk_occupation=2*fsum(occ), kk_energy=energy,
                       scaled_energy=zero.r*energy,
                       energy_tail_bound=ramp_tail(A, T, zero.M, N))


def density():
    for A in (1., 2., 4., 6., 8., 10., 12., 16., 20.):
        for label, T in (("fixed", 1.), ("slow", 1.+A/pi),
                         ("threshold", 1.+3*A/(2*pi))):
            lower, upper = ramp_area_bounds(A, T)
            yield dict(schedule=label, A=A, T=T, mass=1., r=exp(-A),
                       area_energy_lower=lower, area_energy_upper=upper,
                       scaled_lower=exp(-3*A)*lower, scaled_upper=exp(-3*A)*upper)


def run(output):
    output = Path(output)
    output.mkdir(exist_ok=True, parents=True)
    for name, rows in (("kk_modes", modes), ("kk_checks", checks), ("kk_tower", tower),
                       ("kk_density", density)):
        write(output, name, rows())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
