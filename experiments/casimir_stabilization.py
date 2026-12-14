"""Save the analytic Casimir construction and independent continuum controls."""
import argparse
import csv
from math import exp
from pathlib import Path

import numpy as np

from solver.casimir_stabilization import CasimirModel, kernel, tail_bounds
from validation.audit_casimir_stabilization import (positive_potential, reference_density,
                                                   reference_kernel)


def write(folder, name, rows):
    rows = list(rows)
    with (Path(folder)/('casimir_'+name+'.csv')).open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def run(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    vacua, profiles, controls, taylors = [], [], [], []
    for configuration, invn in enumerate((0., .01, .1)):
        model = CasimirModel(bosons=1+2*invn, fermions=2)
        vacua.append(dict(configuration=configuration, inverse_copies=invn, **model.vacuum()))
        times = sorted(set(np.linspace(-1., 2., 241).tolist()+[model.barrier_u]))
        for u in times:
            z = model.z_star*exp(u)
            rho, prime, _ = model.density(z)
            U, U1, U2 = model.potential(u)
            total = model.lambda4+rho
            profiles.append(dict(configuration=configuration, u=u, z=z,
                radius_m=model.radius_m*exp(u), U=U, U_prime=U1, U_second=U2,
                rho_casimir=rho, rho_total=total, z_rho_prime=z*prime,
                pressure_parallel=-total, pressure_circle=-total-z*prime))
        for z in (.3, 1., 2., 3., 5., 10.):
            k = kernel(z)
            H, J, _ = reference_kernel(z)
            rho = model.density(z)[0]
            reference = reference_density(z, model.bosons, model.fermions)[0]
            controls.append(dict(configuration=configuration, z=z,
                H_series=k['H'], H_reference=H, J_series=k['J'], J_reference=J,
                rho_series=rho, rho_reference=reference, **{'H_tail':tail_bounds(z,k['terms'])['H'],
                                                         'J_tail':tail_bounds(z,k['terms'])['J']}))
        for u in (-.0199, -.005, -1e-8, 0., 1e-8, .005, .0199):
            U, U1, U2 = model.potential(u)
            R, R1, R2 = positive_potential(u, model.z_star, model.fermions)
            taylors.append(dict(configuration=configuration, u=u, U=U, force=U1, curvature=U2,
                                U_reference=R, force_reference=R1, curvature_reference=R2))
    kernels = []
    for z in np.geomspace(.05, 40., 31):
        row = kernel(z)
        tail = tail_bounds(z, row['terms'])
        kernels.append(dict(z=z, **row, H_tail=tail['H'], J_tail=tail['J']))
    result = {}
    for name, rows in [('vacua', vacua), ('potential', profiles), ('kernel', kernels),
                       ('controls', controls), ('taylor', taylors)]:
        result[name] = write(folder, name, rows)
    print('Casimir data:', result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
