"""Reproduce axis stress for the original minimal scalar and its conformal control."""
import argparse
from pathlib import Path

from experiments.run import write
from solver.axis_minimal import (CONFIGURATIONS, coefficients, finite_parts,
                                 heat, samples, stress)


def run(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    couplings = (0., 1/6)
    write(folder, 'axis_minimal_coefficients', (coefficients(x) for x in couplings))
    thermal = []
    for x in couplings:
        for t in (.002, .005, .01, .05, .2, 1., 5.):
            K, DA, DB = heat(t, x)
            thermal.append(dict(coupling=x, time=t, K=float(K), DA=float(DA), DB=float(DB)))
    write(folder, 'axis_minimal_heat', thermal)
    cutoffs, controls = [], []
    for x in couplings:
        base = stress(x)
        times, values = samples(x)
        for t, v in zip(times, values):
            I, IA, IB = heat(t, x, integrated=True)
            cutoffs.append(dict(coupling=x, cutoff=float(t), integrated_K=float(I),
                                integrated_DA=float(IA), integrated_DB=float(IB),
                                subtracted_F=float(v[0]), subtracted_DA=float(v[1]),
                                subtracted_DB=float(v[2])))
        for i in range(len(CONFIGURATIONS)):
            part, row = finite_parts(x, i).copy(), stress(x, configuration=i)
            part.update(A=row['azimuthal'], B=row['radial'],
                        delta_A=row['azimuthal']-base['azimuthal'],
                        delta_B=row['radial']-base['radial'])
            controls.append(part)
    write(folder, 'axis_minimal_cutoff', cutoffs)
    write(folder, 'axis_minimal_convergence', controls)
    write(folder, 'axis_minimal_stress', (stress(x, mu) for x in couplings for mu in (.5, 1., 2.)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
