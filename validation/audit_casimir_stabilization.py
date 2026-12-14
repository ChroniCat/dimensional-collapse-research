"""Independent Bose-integral checks of the saved Casimir radion data.

This auditor does not import the Bessel-series solver or its generator.
The reference uses the thermal pressure integral and positive double integrals
near the exact minimum, rather than cancellation of almost equal energies.
"""
import argparse
import csv
from math import acosh, cosh, exp, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.optimize import brentq

from validation.audit import require


COUNTS = dict(vacua=3, potential=726, kernel=31, controls=18, taylor=21)


def occupation(s):
    return exp(-s)/(-np.expm1(-s)) if s < 745 else 0.


def reference_kernel(z):
    """Use the continuum Bose-pressure integral, not any Bessel functions."""
    z = float(z)
    I = quad(lambda s: max(0., s*s-z*z)**1.5*occupation(s),
             z, np.inf, epsabs=3e-14, epsrel=3e-13, limit=160)[0]
    I1 = quad(lambda s: sqrt(max(0., s*s-z*z))*occupation(s),
              z, np.inf, epsabs=3e-14, epsrel=3e-13, limit=160)[0]
    H = 15*I/pi**4
    Hp = -45*z*I1/pi**4
    return H, H-z*Hp/4, reference_jprime(z)


def reference_jprime(z):
    end = acosh(max(1., 700/z))
    value = quad(lambda t: cosh(2*t)*occupation(z*cosh(t)), 0., end,
                 epsabs=2e-14, epsrel=2e-13, limit=120)[0]
    return -45*z**3/(4*pi**4)*value


def reference_density(z, bosons, fermions):
    H, J, Jp = reference_kernel(z)
    a = pi*pi/90
    r = a*(fermions*H-bosons)/z**4
    r1 = 4*a*(bosons-fermions*J)/z**5
    r2 = 4*a*(-5*(bosons-fermions*J)/z**6-fermions*Jp/z**5)
    return r, r1, r2


def reference_vacuum(bosons, fermions):
    z = brentq(lambda z: reference_kernel(z)[1]-bosons/fermions,
               .3, 6., xtol=4e-13)
    lam = -reference_density(z, bosons, fermions)[0]
    return z, lam


def positive_potential(u, zstar, fermions, degree=8):
    """Independent near-minimum energy, force and curvature; U stays ~u^2."""
    points, weights = leggauss(degree)
    points, weights = (points+1)/2, weights/2
    prefactor = 4*(pi*pi/90)*fermions
    q, j_difference = 0., 0.
    for s, weight in zip(points, weights):
        z = zstar*exp(u*s)
        j_difference += weight*(-z*reference_jprime(z))
        inner = 0.
        for t, wt in zip(points, weights):
            zz = zstar*exp(u*s*t)
            inner += wt*(-zz*reference_jprime(zz))
        q += weight*s*z**-4*inner
    q *= prefactor*u*u
    z = zstar*exp(u)
    q1 = prefactor*z**-4*u*j_difference
    q2 = -4*q1-prefactor*z**-3*reference_jprime(z)
    factor = exp(-2*u)
    return factor*q, factor*(q1-2*q), factor*(q2-4*q1+4*q)


def _read(folder, name):
    with (Path(folder)/('casimir_'+name+'.csv')).open(newline='', encoding='utf8') as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    require(len(rows) == COUNTS[name], name+' record count')
    require(all(np.isfinite(list(row.values())).all() for row in rows), name+' finite data')
    return rows


def audit(folder):
    data = {name: _read(folder, name) for name in COUNTS}
    found = {p.name for p in Path(folder).glob('casimir_*.csv')}
    require(found == {'casimir_'+name+'.csv' for name in COUNTS}, 'complete Casimir manifest')
    vacua = {}
    for row in data['vacua']:
        b, f = row['bosons'], row['fermions']
        require(b == 1+2*row['inverse_copies'] and f == 2., 'large-N field counting')
        z, lam = reference_vacuum(b, f)
        require(abs(z-row['z_star']) < 2e-11, 'independent stationary radius')
        require(abs(lam-row['lambda4_over_m4']) < 2e-13, 'independent tuned cosmological density')
        require(abs(row['radius_m']-z/(2*pi)) < 4e-12, 'physical radius normalization')
        _, r1, r2 = reference_density(z, b, f)
        require(abs(z*r1) < 2e-13, 'original four-dimensional circle pressure vanishes')
        require(abs(row['U_second']-z*z*r2) < 4e-12, 'canonical radion curvature')
        require(abs(row['radion_mass2_coefficient']-z*z*r2/2) < 2e-12, 'canonical mass factor')
        require(abs(row['kk_gap_over_m']*row['radius_m']-1) < 2e-13, 'KK gap at the vacuum')
        require(row['U_second'] > 0 and row['barrier_height'] > 0, 'finite stable minimum and barrier')
        vacua[int(row['configuration'])] = (row, z, lam)
    require(set(vacua) == {0, 1, 2}, 'three species-count controls')
    max_profile = max_kernel = max_taylor = max_force = 0.
    for row in data['potential']:
        vacuum, zstar, lam = vacua[int(row['configuration'])]
        u, z = row['u'], row['z']
        require(abs(z-zstar*exp(u)) < 3e-10, 'radial coordinate map')
        if abs(u) < .02:
            expected = positive_potential(u, zstar, vacuum['fermions'], degree=6)
        else:
            r, rp, rpp = reference_density(z, vacuum['bosons'], vacuum['fermions'])
            q, factor = lam+r, exp(-2*u)
            expected = (factor*q, factor*(-2*q+z*rp), factor*(4*q-3*z*rp+z*z*rpp))
        for key, value in zip(('U', 'U_prime', 'U_second'), expected):
            error = abs(row[key]-value)/(1+abs(value))
            max_profile = max(max_profile, error)
            require(error < 8e-12, 'independent potential profile '+key)
        total = exp(2*u)*expected[0]
        radial = exp(2*u)*(expected[1]+2*expected[0])
        stress = dict(rho_casimir=total-lam, rho_total=total, z_rho_prime=radial,
                      pressure_parallel=-total, pressure_circle=-total-radial)
        for key, value in stress.items():
            require(abs(row[key]-value) < 3e-11*(1+abs(value)),
                    'independent four-dimensional stress '+key)
        require(row['U'] >= 0, 'stored nonnegative potential')
        require(abs(row['rho_total']+row['pressure_parallel']) < 2e-13, 'external Lorentz stress')
        require(abs(row['pressure_circle']+row['rho_total']+row['z_rho_prime']) < 2e-13,
                'original compact pressure formula')
    for row in data['kernel']:
        H, J, Jp = reference_kernel(row['z'])
        for key, value in (('H', H), ('J', J), ('J_prime', Jp)):
            error = abs(row[key]-value)
            max_kernel = max(max_kernel, error)
            require(error < 3e-12, 'independent continuum kernel '+key)
        require(row['H'] > 0 and row['J'] > row['H'] and row['L'] > row['J'],
                'positive monotone kernel hierarchy')
        require(row['J_prime'] < 0 and row['L_prime'] < 0, 'strict derivatives')
        require(row['H_tail'] >= 0 and row['J_tail'] >= row['H_tail'], 'analytic tail display')
    for row in data['controls']:
        H, J, _ = reference_kernel(row['z'])
        vacuum, _, _ = vacua[int(row['configuration'])]
        rho = reference_density(row['z'], vacuum['bosons'], vacuum['fermions'])[0]
        for key, value in (('H_reference', H), ('J_reference', J)):
            require(abs(row[key]-value) < 2e-13, 'stored independent reference')
        for key in ('rho_series', 'rho_reference'):
            require(abs(row[key]-rho) < 3e-12*(1+abs(rho)), 'independent Casimir density')
        max_force = max(max_force, abs(row['H_series']-H), abs(row['J_series']-J))
        require(max(abs(row['H_series']-H), abs(row['J_series']-J)) < 3e-12,
                'Bessel versus continuum reference')
    for row in data['taylor']:
        vacuum, zstar, _ = vacua[int(row['configuration'])]
        expected = positive_potential(row['u'], zstar, vacuum['fermions'], degree=10)
        for key, value in zip(('U_reference', 'force_reference', 'curvature_reference'), expected):
            require(abs(row[key]-value) < 4e-12, 'positive-integral saved reference')
        for key, value in zip(('U', 'force', 'curvature'), expected):
            error = abs(row[key]-value)/(abs(value)+1e-28)
            max_taylor = max(max_taylor, error)
            require(error < 3e-10, 'near-minimum Taylor versus positive integral')
    summary = dict(tables=len(COUNTS), rows=sum(COUNTS.values()),
                   max_profile_mixed_error=max_profile, max_kernel_absolute_error=max_kernel,
                   max_bessel_integral_difference=max_force, max_taylor_relative_error=max_taylor)
    print('Casimir stabilization audit passed:', summary)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, nargs='?', default=Path('results'))
    audit(parser.parse_args().folder)
