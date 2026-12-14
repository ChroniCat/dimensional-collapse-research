"""Reproduce continuum thickness, energy, and fixed-mass grid probes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import exp, log, pi, sqrt
from pathlib import Path

from experiments.run import write
from solver import axis_constitutive as model


POWERS = (0., .5, 1., 1.5, 2., 2.5)
WIDTHS = (1., .5, .2, .1, .05, .02, .01, .005, .002, .001, .0001, .00001, .000001)
CONFINEMENTS = (model.AXIS_CONFINEMENT, 30., 100., 300., 1000.)
BOUND_POWERS = (2., 2.25, 2.5, 2.75)
GRID_POWERS = (0., .5, 1., 1.5, 2., 2.5, 3.)
GRIDS = {2: (4, 8, 16, 32, 64, 128, 256), 3: (4, 8, 16, 32, 64)}


def slab_case(case):
    p, h = case
    energy, slope = model.slab_quadrature(h, p)
    finite = p < 2
    return dict(power=p, width=h, normal_rms=h/sqrt(12), energy=model.slab_energy(h, p),
                plane_finite=int(finite), plane_energy=pi/(6*(2-p)) if finite else 0.,
                energy_minus_plane=model.slab_plane_gap(h, p) if finite else 0.,
                slope_over_width=model.slope_over_width(log(h), p),
                energy_quad=energy, slope_quad=slope)


def equilibrium_case(case):
    p, b = case
    l, h, stiffness = model.slab_equilibrium(p, b)
    energy = model.slab_energy(h, p)
    trap = b*h*h/24
    finite = p < 2
    gap = model.slab_plane_gap(h, p) if finite else 0.
    asymptotic = (-b/(2*pi)-5/12 if p == 0 else
                  log(24*pi/(b*p*(p+1)*(3-p)*(4-p)))/p)
    return dict(power=p, confinement=b, log_width=l, width=h, normal_rms=h/sqrt(12),
                contact_energy=energy, trap_energy=trap, total_energy=energy+trap,
                plane_finite=int(finite), contact_minus_plane=gap,
                total_minus_plane=gap+trap if finite else 0., stiffness=stiffness,
                log_asymptotic_width=asymptotic,
                stationarity=model.slope_over_width(l, p)+b/12)


def bound_case(case):
    p, R2, E = case
    return dict(power=p, moment_bound=R2, energy_bound=E,
                riesz_ceiling=model.riesz_ceiling(p, E),
                log_explicit_floor=model.explicit_log_floor(p, E, R2),
                log_refined_floor=model.refined_log_floor(p, E, R2))


def lattice_case(case):
    d, n, p = case
    energy = model.periodic_grid_energy(d, n, p)
    scaled = 2**d*energy
    finite = p < d
    divisor = 1. if finite else log(n) if p == d else n**(p-d)
    return dict(dimension=d, n=n, power=p, nodes=n**d, site_mass=float(n**(-d)),
                pair_energy=energy, scaled_energy=scaled, continuum_finite=int(finite),
                continuum_energy=model.uniform_grid_continuum_energy(d, p) if finite else 0.,
                comparison_scale=scaled/divisor)


def run(folder, jobs=3):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    if jobs < 1:
        raise ValueError('jobs must be positive')
    tasks = [('slab', slab_case, list(product(POWERS, WIDTHS))),
             ('equilibria', equilibrium_case, list(product(POWERS, CONFINEMENTS))),
             ('bounds', bound_case, list(product(BOUND_POWERS, (1., 4.), (1., 3., 10.)))),
             ('lattice', lattice_case, [(d, n, p) for d, ns in GRIDS.items()
                                      for p in GRID_POWERS for n in ns])]
    if jobs == 1:
        for name, function, cases in tasks:
            rows = list(map(function, cases))
            write(folder, 'axis_constitutive_'+name, rows)
            print('Axis constitutive', name, len(rows), flush=True)
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for name, function, cases in tasks:
                rows = list(pool.map(function, cases))
                write(folder, 'axis_constitutive_'+name, rows)
                print('Axis constitutive', name, len(rows), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    parser.add_argument('--jobs', type=int, default=3)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    run(args.output, jobs=args.jobs)
