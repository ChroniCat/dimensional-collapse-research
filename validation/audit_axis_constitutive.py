"""Audit continuum records without importing the generating solver.

The checks use weighted radial pair integrals, a logarithmic Laplace integral
for Gaussian energy, and independent integer-shell counts for particle grids.
"""
import argparse
from collections import Counter
import csv
from itertools import product
from math import exp, expm1, fsum, gamma, isclose, isfinite, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from validation.audit import require


def kernel(r, p):
    if r >= 1:
        return 0.
    if p == 0:
        return r-1-log(r)
    return (expm1(-p*log(r))+p*(r-1))/(p*(p+1))


def radial_pair_integrals(h, p):
    """Return slab energy, slope/h, and the finite-plane energy difference.

    The singular power is absorbed into QUADPACK's algebraic endpoint weight.
    The gap has its own integral, so tiny differences are never obtained by
    subtracting rounded energies.
    """
    options = dict(epsabs=3e-12, epsrel=3e-12, limit=200)
    if p == 0:
        inside = 2*pi*h*h*quad(lambda x: x*x*(1-x/2)*kernel(h*x, p), 0, 1, **options)[0]
        slope = -2*pi*quad(lambda x: x*x*(1-x)*kernel(h*x, p), 0, 1, **options)[0]
        gap = -pi*h*h*quad(lambda x: x*(1-x)**2*kernel(h*x, p), 0, 1, **options)[0]
    else:
        def regular(x):
            r = h*x
            return (1+p*r**(p+1)-(p+1)*r**p)/(p*(p+1))
        inside = 2*pi*h**(2-p)*quad(lambda x: (1-x/2)*regular(x), 0, 1,
                                  weight='alg', wvar=(2-p, 0), **options)[0]
        slope = -2*pi*h**(-p)*quad(lambda x: (1-x)*regular(x), 0, 1,
                                 weight='alg', wvar=(2-p, 0), **options)[0]
        gap = (-pi*h**(2-p)*quad(lambda x: (1-x)**2*regular(x), 0, 1,
                                weight='alg', wvar=(1-p, 0), **options)[0]
               if p < 2 else None)
    outside = pi*quad(lambda y: exp(2*y)*kernel(exp(y), p), log(h), 0, **options)[0]
    return inside+outside, slope, gap


def gaussian_laplace_integral(p, l, R2):
    """Riesz energy using t=exp(u), independent of the solver's special function."""
    L2 = (R2-exp(2*l))/2
    a, b = log(4*L2), log(4)+2*l
    def integrand(u):
        exponent = p*u/2-float(np.logaddexp(0., a+u))-.5*float(np.logaddexp(0., b+u))
        return exp(exponent)/gamma(p/2)
    options = dict(epsabs=2e-10, epsrel=3e-11, limit=200)
    return fsum(quad(integrand, left, right, **options)[0]
                for left, right in ((-np.inf, -a), (-a, -b), (-b, np.inf)))


def read(folder, name, fields, count):
    with (folder/('axis_constitutive_'+name+'.csv')).open(encoding='utf8') as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames == fields.split(), name+' header')
        rows = []
        for row in reader:
            require(None not in row and all(row.values()), name+' complete record')
            data = {key: float(value) for key, value in row.items()}
            require(all(isfinite(value) for value in data.values()), name+' finite values')
            rows.append(data)
    require(len(rows) == count, name+' record count')
    return rows


def indexed(rows, fields):
    result = {tuple(row[key] for key in fields.split()): row for row in rows}
    require(len(result) == len(rows), 'unique '+fields)
    return result


def close(a, b, label, rel=3e-10, absolute=3e-12):
    require(isclose(a, b, rel_tol=rel, abs_tol=absolute), f'{label}: {a} != {b}')


def audit(folder):
    folder = Path(folder)
    powers = (0., .5, 1., 1.5, 2., 2.5)
    widths = (1., .5, .2, .1, .05, .02, .01, .005, .002, .001, .0001, .00001, .000001)
    slab = read(folder, 'slab', 'power width normal_rms energy plane_finite plane_energy '
                'energy_minus_plane slope_over_width energy_quad slope_quad', 78)
    rows = indexed(slab, 'power width')
    require(set(rows) == set(product(powers, widths)), 'slab parameter grid')
    max_energy_error = max_slope_error = 0.
    for (p, h), r in rows.items():
        E, g, gap = radial_pair_integrals(h, p)
        close(r['normal_rms'], h/sqrt(12), 'full-width to normal-RMS conversion')
        for key in ('energy', 'energy_quad'):
            close(r[key], E, 'independent slab pair energy')
            max_energy_error = max(max_energy_error, abs(r[key]-E)/max(1., E))
        for key in ('slope_over_width', 'slope_quad'):
            close(r[key], g, 'independent thickness derivative')
            max_slope_error = max(max_slope_error, abs(r[key]-g)/max(1., abs(g)))
        require(E > 0 and g < 0, 'positive contact energy and negative thickness slope')
        require(r['plane_finite'] == int(p < 2), 'planar integrability flag')
        if p < 2:
            close(r['plane_energy'], pi/(6*(2-p)), 'finite plane energy')
            close(r['energy_minus_plane'], gap, 'independent thin gap', rel=3e-10, absolute=0.)
            close(r['energy'], r['plane_energy']+r['energy_minus_plane'], 'plane reconstruction')
            require(r['energy_minus_plane'] < 0, 'opening a finite-energy plane lowers contact energy')
        else:
            require(r['plane_energy'] == r['energy_minus_plane'] == 0,
                    'infinite-plane fields are unavailable placeholders')
    # The logarithmic coefficient is checked from successive finite widths.
    p2a, p2b = rows[2., 1e-5], rows[2., 1e-6]
    close((p2b['energy']-p2a['energy'])/log(10), pi/6, 'critical slab logarithm', absolute=2e-11)

    equilibria = read(folder, 'equilibria', 'power confinement log_width width normal_rms '
        'contact_energy trap_energy total_energy plane_finite contact_minus_plane total_minus_plane '
        'stiffness log_asymptotic_width stationarity', 30)
    eq = indexed(equilibria, 'power confinement')
    bvalues = sorted({r['confinement'] for r in equilibria})
    require(len(bvalues) == 5, 'confinement grid size')
    close(bvalues[0], 3/.19-2, 'instantaneous regular-axis confinement normalization')
    require(bvalues[1:] == [30., 100., 300., 1000.], 'confinement probes')
    require(set(eq) == set(product(powers, bvalues)), 'equilibrium grid')
    for (p, b), r in eq.items():
        h, l = r['width'], r['log_width']
        require(0 < h < 1 and l < 0, 'resolved positive equilibrium width')
        close(log(h), l, 'log width', absolute=3e-11)
        close(r['normal_rms'], h/sqrt(12), 'equilibrium RMS', absolute=0.)
        E, g, gap = radial_pair_integrals(h, p)
        close(g, -b/12, 'stationarity from the pair integral', absolute=3e-10)
        require(abs(r['stationarity']) < 2e-9, 'stored stationarity residual')
        close(r['contact_energy'], E, 'equilibrium energy')
        close(r['trap_energy'], b*h*h/24, 'quadratic confinement', absolute=0.)
        close(r['total_energy'], E+r['trap_energy'], 'total restricted energy')
        # Derivative of the integral-derived slope is independently differenced.
        step = 2e-5
        gp = radial_pair_integrals(h*exp(step), p)[1]
        gm = radial_pair_integrals(h*exp(-step), p)[1]
        close(r['stiffness'], (gp-gm)/(2*step), 'positive width-family curvature', rel=2e-8)
        require(r['stiffness'] > 0 and r['plane_finite'] == int(p < 2), 'restricted stability and flag')
        expected_asymptotic = (-b/(2*pi)-5/12 if p == 0 else
                              log(24*pi/(b*p*(p+1)*(3-p)*(4-p)))/p)
        close(r['log_asymptotic_width'], expected_asymptotic, 'large-confinement asymptote')
        if p < 2:
            close(r['contact_minus_plane'], gap, 'tiny equilibrium plane gap', absolute=0.)
            close(r['total_minus_plane'], gap+b*h*h/24, 'plane is not a local minimum',
                  rel=3e-8, absolute=0.)
            require(r['total_minus_plane'] < 0, 'finite quadratic trap cannot stabilize zero width')
        else:
            require(r['contact_minus_plane'] == r['total_minus_plane'] == 0,
                    'infinite plane cannot have a finite energy gap')

    bounds = read(folder, 'bounds', 'power moment_bound energy_bound riesz_ceiling '
                  'log_explicit_floor log_refined_floor', 24)
    bound_rows = indexed(bounds, 'power moment_bound energy_bound')
    require(set(bound_rows) == set(product((2., 2.25, 2.5, 2.75), (1., 4.), (1., 3., 10.))),
            'energy-moment bound grid')
    constant = 60*sqrt(pi)/(49*sqrt(7))
    for (p, R2, E), r in bound_rows.items():
        B = 2*p*(p+1)*E+(p+1)
        close(r['riesz_ceiling'], B, 'contact minorant gives a Riesz ceiling')
        l = r['log_explicit_floor']
        if p == 2:
            lower = 2*constant/(3*sqrt(5)*R2)*(.5*log(R2)-l)
        else:
            lower = (2*constant/(3*sqrt(5)*gamma(p/2)*R2*(p-2))
                     *(exp((2-p)*l)-R2**((2-p)/2)))
        close(lower, B, 'analytic lower-bound inversion')
        s = r['log_refined_floor']
        require(l < s <= .5*log(R2/3), 'refined and analytic floors ordered')
        close(constant*gaussian_laplace_integral(p, s, R2), B,
              'independent Gaussian Laplace inversion', rel=3e-10)

    lattice = read(folder, 'lattice', 'dimension n power nodes site_mass pair_energy scaled_energy '
                   'continuum_finite continuum_energy comparison_scale', 84)
    grids = {2: (4, 8, 16, 32, 64, 128, 256), 3: (4, 8, 16, 32, 64)}
    grid_powers = (0., .5, 1., 1.5, 2., 2.5, 3.)
    lat = indexed(lattice, 'dimension n power')
    require(set(lat) == {(d, n, p) for d, ns in grids.items() for n in ns for p in grid_powers},
            'fixed-mass lattice grid')
    shells = {(d, n): Counter(sum(min(k, n-k)**2 for k in coordinates)
                              for coordinates in product(range(n), repeat=d))
              for d, ns in grids.items() for n in ns}
    for (dimension, nvalue, p), r in lat.items():
        d, n = int(dimension), int(nvalue)
        N = n**d
        require(r['nodes'] == N, 'grid site count')
        close(r['site_mass'], 1/N, 'fixed total mass', absolute=0.)
        energy = fsum(count*kernel(2*sqrt(radius)/n, p)
                      for radius, count in shells[d, n].items() if 0 < 4*radius < n*n)/(2*N)
        close(r['pair_energy'], energy, 'independent shell pair sum')
        close(r['scaled_energy'], 2**d*energy, 'periodic volume normalization')
        require(r['continuum_finite'] == int(p < d), 'dimension-dependent continuum threshold')
        if p < d:
            close(r['continuum_energy'], pi/(6*(d-p)), 'uniform continuum integral')
            divisor = 1.
        else:
            require(r['continuum_energy'] == 0, 'unavailable divergent continuum field')
            divisor = log(n) if p == d else n**(p-d)
        close(r['comparison_scale'], r['scaled_energy']/divisor, 'critical growth normalization')
    for d, ns in grids.items():
        last, previous = lat[d, ns[-1], float(d)], lat[d, ns[-2], float(d)]
        slope = (last['scaled_energy']-previous['scaled_energy'])/log(2)
        close(slope, pi/6, 'critical lattice logarithm', absolute=7e-5)
        for p in grid_powers:
            sequence = [lat[d, n, p]['scaled_energy'] for n in ns]
            require(all(a < b for a, b in zip(sequence, sequence[1:])), 'observed grid refinement')
            if p < d:
                limit = pi/(6*(d-p))
                require(abs(sequence[-1]-limit) < .8*abs(sequence[-2]-limit),
                        'finite-energy convergence trend')
            elif p > d:
                ratio = (sequence[-1]-sequence[-2])/(sequence[-2]-sequence[-3])
                close(ratio, 2**(p-d), 'power-law lattice growth', absolute=1e-3)
    print('Axis constitutive audit: 216 records; independent energy error',
          format(max_energy_error, '.3g'), 'slope error', format(max_slope_error, '.3g'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', nargs='?', type=Path, default=Path('results'))
    audit(parser.parse_args().folder)
