"""Round 11: constraint evolution and analytic bosonic-circle gap bounds."""
import csv
import argparse
from math import exp
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from solver.lightcone_constraints import (circle_vacuum_bound,
    constraint_residual, densities, reconstruct_longitudinal, spectral_derivative)


def trajectory(beta=1., a=1., initial_mass=.3):
    modes = np.array([0., 1., 3.])
    sigma = 2*np.pi*np.arange(65)/65
    basis = np.cos(modes[:, None]*sigma[None, :])
    q, v = np.array([.4, .3, .15]), np.array([.1, -.2, .05])
    y, dy = q@basis, v@basis
    h, j = densities(y, dy, initial_mass)
    u, du = reconstruct_longitudinal(h, j, a, beta)
    initial = np.concatenate([q, v, u, du])
    gamma = a*beta

    def rhs(t, state):
        mass = initial_mass*exp(gamma*t)
        q, v = state[:3], state[3:6]
        u, du = state[6:71], state[71:]
        y = q@basis
        return np.concatenate([v, -(modes*modes+mass*mass)*q,
            du, spectral_derivative(u, 2)+beta*mass*mass*y*y])

    times = np.linspace(0., 2., 9)
    sol = solve_ivp(rhs, (0., 2.), initial, t_eval=times, method='DOP853',
                    rtol=2e-11, atol=2e-13, max_step=.025)
    if not sol.success:
        raise RuntimeError(sol.message)
    rows = []
    for t, state in zip(sol.t, sol.y.T):
        mass = initial_mass*exp(gamma*t)
        y, dy = state[:3]@basis, state[3:6]@basis
        u, du = state[6:71], state[71:]
        ddu = rhs(t, state)[71:]
        h, j = densities(y, dy, mass)
        shape, predicted_du = reconstruct_longitudinal(h, j, a, beta)
        rows.append(dict(beta=beta, a=a, worldsheet_gamma=gamma,
            worldsheet_tau=t, worldsheet_M=mass,
            virasoro_residual=constraint_residual(y, dy, u, du, ddu, a, beta),
            mean_energy_residual=abs(a*du.mean()-h.mean()),
            longitudinal_shape_error=float(np.max(np.abs(u-u.mean()-shape))),
            longitudinal_velocity_error=float(np.max(np.abs(du-predicted_du))),
            level_matching_residual=abs(j.mean()),
            longitudinal_spatial_spread=float(np.ptp(u))))
    return rows


def run(output=None):
    target = Path(output) if output is not None else Path(__file__).resolve().parents[1]/'results'
    target.mkdir(parents=True, exist_ok=True)
    constraints = []
    for beta, a, mass in ((1., 1., .3), (.7, 1.3, .8), (.4, 2., .5)):
        constraints.extend(trajectory(beta, a, mass))
    circles = [circle_vacuum_bound(ratio*rate, rate)
               for rate in (.3, 1., 2., 5.) for ratio in (3., 10., 30.)]
    counts = {}
    for filename, rows in (('lightcone_constraints.csv', constraints),
                           ('lightcone_bosonic_gap.csv', circles)):
        with (target/filename).open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        print(f'{filename}: {len(rows)} rows')
        counts[filename] = len(rows)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    run(args.output)


if __name__ == '__main__':
    main()
