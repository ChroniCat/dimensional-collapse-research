"""Audit nine radial-quantum tables without importing a solver or generator.

This checks saved cutoff subtractions and independently refits them, recomputes
curvature contractions, Ward derivatives, boosts and exterior proper-time
integrals. It is a reproducibility audit, not a continuum interval certificate.
"""
import argparse
from itertools import product
from math import cos, cosh, exp, isclose, log, pi, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from validation.audit import require
from validation.audit_round3 import close, index, read

DEN = 16*pi*pi
STRESS = ('r rho h coupling mu wick wick_prime wick_second DA DB DC lap_wick '
          'local_zeta0 energy azimuthal radial circle trace fit_residual')


def geometry(rho, z):
    h, r = 1/cosh(rho)**2, tanh(rho)
    sec = np.array([[0., 2*h-1, -1., -h], [2*h-1, 0., -1., -h],
                    [-1., -1., 0., 2*h], [-h, -h, 2*h, 0.]])
    ric = sec.sum(axis=1)
    R = sum(ric)
    lapR = -16*h*h
    a1 = (1/6-z)*R
    a2 = ((5-60*z+180*z*z)*R*R-2*(ric@ric)+4*np.sum(sec**2)
          +(12-60*z)*lapR)/360
    Rp, Rpp = -8*r*h, 16*h-24*h*h
    # Tensor Laplacian includes rotations of the radial orthonormal frame.
    lr = np.array([2*h-6*h*h, -4*h, -4*h*h])
    M = []
    for i, HessR, lapRic in zip((0, 2, 3), (r*Rp, Rpp, -8*h*h), lr):
        M.append((z-1/6)*R*ric[i]/6+(1/30-z/6)*HessR-lapRic/60
                 +ric[i]**2/45-2*(sec[i]@sec[i])/90-(sec[i]@ric)/90)
    return h, r, R, ric[[0, 2, 3]], a1, a2, np.array(M)


def _original_parts(c, bar):
    F, Fp, Fpp, DA, DB = bar
    h, r, z = c['h'], c['r'], c['coupling']
    fg = h*F+c['c0']
    fgp = h*Fp-2*r*h*F+c['c0p']
    fgpp = h*Fpp-4*r*h*Fp+(4*h-6*h*h)*F+c['c0pp']
    lap = fgpp+(2*r+h/r)*fgp if r else 2*fgpp
    common = (h*h*c['a2bar']-c['a2'])/(2*DEN)
    da = h*h*DA+common-2*h*c['c2A']
    db = h*h*DB-h*r*Fp+h*r*r*F+common+c['c0pp']/4-2*c['c2rad']
    dc = lap/2-z*c['R']*fg+c['a2']/DEN-2*da-db
    return np.array([fg, fgp, fgpp, lap, da, db, dc])


def audit(folder):
    folder = Path(folder)
    xs, rh = (0., 1/6), (0., .7, 1.5, 2.5, 3.)
    coefficient_fields = ('rho r h coupling R a1 a1p a1pp a2 Qbar a1bar a2bar '
                          'c0 c0p c0pp c2rad c2A RicA MA c2A c2barA '
                          'RicB MB c2B c2barB RicC MC c2C c2barC')
    # c2A is the sphere-separation coefficient; the diagonal gradient residue
    # would otherwise collide with this name. The generator uses heat_c2A below.
    coefficient_fields = coefficient_fields.replace('RicA MA c2A c2barA', 'RicA MA heat_c2A c2barA')
    coeffs = read(folder, 'axis_radial_coefficients', 10, coefficient_fields)
    cs = index(coeffs, 'rho coupling', product(rh, xs))
    for c in coeffs:
        h, r, R, Ric, a1, a2, M = geometry(c['rho'], c['coupling'])
        for key, exact in [('h', h), ('r', r), ('R', R), ('a1', a1), ('a2', a2)]:
            close(c[key], exact, 'independent radial geometry '+key)
        for i, label in enumerate('ABC'):
            close(c['Ric'+label], Ric[i], 'Ricci contraction')
            close(c['M'+label], M[i], 'off-diagonal U1 derivative')
            key = 'heat_c2A' if label == 'A' else 'c2'+label
            close(c[key], a2/2+M[i], 'gradient logarithmic residue')
        z, b = c['coupling'], 1-6*c['coupling']
        Q = 1+4*z+b/h
        close(c['Qbar'], Q, 'singular auxiliary potential')
        close(c['a1bar'], 10/6-Q, 'auxiliary a1')
        abar2 = (5*100-2*34+2*68-60*10*Q+180*Q*Q-60*4*b/(h*h))/360
        close(c['a2bar'], abar2, 'auxiliary a2')
        close(c['c0'], ((1+h)/6-a1*log(h)/2)/(8*pi*pi), 'diagonal parametrix difference')
        close(c['heat_c2A'], h*h*c['c2barA'], 'tangential logarithm matching')

    control_fields = ('rho coupling configuration lower upper degree tail angular_direct modes '
                      'wick wick_prime wick_second lap_wick DA DB DC Fbar Fbar_prime '
                      'Fbar_second DAbar DBbar fit_residual A B C delta_A delta_B delta_C')
    controls = read(folder, 'axis_radial_convergence', 50, control_fields)
    grid = [(p, z, i) for p in rh for z in xs
            for i in (range(6) if p in (0., .7) else range(5) if p < 3 else range(3))]
    ct = index(controls, 'rho coupling configuration', grid)
    configs = ((.002, 4, 48, 0), (.0015, 4, 48, 0), (.003, 4, 48, 0),
               (.002, 5, 48, 0), (.002, 4, 64, 0), (.002, 4, 48, 1))
    maximum = 0.
    for q in controls:
        c = cs[q['rho'], q['coupling']]
        cfg = configs[int(q['configuration'])]
        for key, value in zip(('lower', 'degree', 'tail', 'angular_direct'),
                              (cfg[0]*c['h'], *cfg[1:])):
            close(q[key], value, 'control metadata '+key)
        close(q['upper'], 7*q['lower'], 'cutoff window')
        require(q['modes'] > 1000 and q['fit_residual'] >= 0, 'control diagnostics')
        base = ct[q['rho'], q['coupling'], 0]
        for label in 'ABC':
            delta = q[label]-base[label]
            close(q['delta_'+label], delta, 'recorded stress variation', tol=2e-10)
            require(abs(delta) < 3e-9, 'radial convergence envelope')
            maximum = max(maximum, abs(delta))
        calculated = _original_parts(c, [q[k] for k in ('Fbar', 'Fbar_prime', 'Fbar_second', 'DAbar', 'DBbar')])
        for key, value in zip(('wick', 'wick_prime', 'wick_second', 'lap_wick', 'DA', 'DB', 'DC'), calculated):
            close(q[key], value, 'finite-part frame conversion '+key, tol=5e-11)

    names = ('Fbar', 'Fbar_prime', 'Fbar_second', 'DAbar', 'DBbar')
    cutoff_fields = 'rho coupling cutoff '+' '.join('subtracted_'+k+' integrated_'+k for k in names)
    cutoffs = read(folder, 'axis_radial_cutoff', 130, cutoff_fields)
    for rho, z in product(rh, xs):
        rows = [q for q in cutoffs if q['rho'] == rho and q['coupling'] == z]
        require(len(rows) == 13, 'cutoff grid length')
        c = cs[rho, z]
        ap, app = -2*(1-6*z)*c['r']/c['h'], 2*(1-6*z)-4*(1-6*z)/c['h']
        for q in rows:
            t = q['cutoff']
            logs = log(t)+np.euler_gamma
            counter = np.array([1/t-c['a1bar']*logs, -ap*logs, -app*logs,
                                .25/t**2+(c['a1bar']/2-1/6)/t-c['c2barA']*logs,
                                .25/t**2+(c['a1bar']/2-2/3)/t-c['c2barB']*logs])/DEN
            for key, value in zip(names, counter):
                raw = q['integrated_'+key]
                close(raw-value, q['subtracted_'+key], 'raw cutoff subtraction',
                      tol=5e-15*abs(raw)+1e-10)
        t = np.array([q['cutoff'] for q in rows])
        values = [[q['subtracted_'+k] for k in names] for q in rows]
        fitted = np.polynomial.polynomial.polyfit(t/t[-1], values, 4)[0]
        for k, value in zip(names, fitted):
            close(ct[rho, z, 0][k], value, 'independent extrapolation '+k, tol=3e-10)

    states = read(folder, 'axis_radial_stress', 72, STRESS)
    radii = tuple(np.arange(31)/100*3)+(.925, .95, .975, .99, .995)
    ss = index(states, 'coupling r', product(xs, radii))
    for q in states:
        r, h, z = q['r'], q['h'], q['coupling']
        close(h, 1-r*r, 'radial coordinate map')
        lap = q['wick_second']+(2*r+h/r)*q['wick_prime'] if r else 2*q['wick_second']
        close(q['lap_wick'], lap, 'scalar Laplacian')
        close(lap, 2*(2*q['DA']+q['DB']+q['DC'])+2*z*(4*h-6)*q['wick']-2*q['local_zeta0'],
              'spectral field identity')
        hessian = [r*q['wick_prime'], q['wick_second'], h/r*q['wick_prime'] if r else q['wick_second']]
        Ric = [h-2, 2*h-2, 0.]
        for key, D, H, R in zip(('azimuthal', 'radial', 'circle'),
                                (q['DA'], q['DB'], q['DC']), hessian, Ric):
            close(q[key], D+(z-.25)*lap-z*H+z*R*q['wick'], 'metric-variation stress '+key)
        close(q['energy'], -q['azimuthal'], 'Lorentzian static energy')
        close(q['trace'], 2*q['azimuthal']+q['radial']+q['circle'], 'trace')
        close(q['trace'], (3*z-.5)*lap+q['local_zeta0'], 'trace Ward identity')
    close(ss[0., 0.]['energy'], .002043531873209481, 'round-seven continuous-spectrum axis', tol=2e-9)

    comparisons = read(folder, 'axis_radial_comparison', 19,
                       'coupling r mu A B C reference_A reference_B reference_C')
    largest_reference = 0.
    for q in comparisons:
        for label in 'ABC':
            error = abs(q[label]-q['reference_'+label])
            require(error < 2e-9, 'independent original/conformal reference')
            largest_reference = max(largest_reference, error)

    wards = read(folder, 'axis_radial_conservation', 18,
                 'rho r coupling mu configuration step Bminus2 Bminus1 Bcenter Bplus1 Bplus2 A C derivative connection residual')
    largest_ward = 0.
    for q in wards:
        derivative = (q['Bminus2']-8*q['Bminus1']+8*q['Bplus1']-q['Bplus2'])/(12*q['step'])
        connection = 2*q['r']*(q['Bcenter']-q['A'])+(1-q['r']**2)/q['r']*(q['Bcenter']-q['C'])
        close(q['derivative'], derivative, 'independent radial derivative')
        close(q['connection'], connection, 'Christoffel contribution')
        close(q['residual'], derivative+connection, 'differential Ward residual')
        require(abs(q['residual']) < 1e-8, 'covariant conservation numerical control')
        largest_ward = max(largest_ward, abs(q['residual']))

    falls = read(folder, 'axis_radial_fall', 122,
                 'proper r coupling mu gamma static_energy energy radial azimuthal circle flux_magnitude trace')
    ft = index(falls, 'coupling proper', product(xs, (i*pi/60 for i in range(61))))
    for z in xs:
        for i in range(61):
            q, mirror = ft[z, i*pi/60], ft[z, (60-i)*pi/60]
            u = .9*cos(q['proper'])/sqrt(.19)
            close(q['r'], abs(u)/sqrt(1+u*u), 'common orbit', tol=1e-13)
            g2 = (1-q['r']**2)/.19
            close(q['gamma']**2, g2, 'common geodesic boost')
            B = (q['radial']+(g2-1)*q['azimuthal'])/g2
            close(q['energy'], -q['azimuthal']+(g2-1)*(B-q['azimuthal']), 'infall energy')
            close(q['flux_magnitude'], sqrt(g2*max(0., g2-1))*abs(B-q['azimuthal']), 'infall flux')
            close(q['energy']*q['radial']-q['flux_magnitude']**2, -q['azimuthal']*B, 'boost determinant')
            close(q['trace'], -q['energy']+q['radial']+q['azimuthal']+q['circle'], 'boost invariant trace')
            for key in ('energy', 'radial', 'circle', 'flux_magnitude'):
                close(q[key], mirror[key], 'smooth pass-through reflection', tol=4e-9)
    close(ft[0., 30*pi/60]['energy'], .010762040057851325, 'round-seven common-axis energy', tol=2e-8)

    exterior = read(folder, 'axis_radial_asymptotic', 24,
                    STRESS.replace('rho ', '')+' winding_terms')
    ex = index(exterior, 'coupling mu winding_terms', product(xs, (.5, 1., 2.), (2, 4, 8, 12)))
    image_F, image_A = [], []
    for n in range(1, 7):
        a = pi*pi*n*n
        def kernel(t):
            return exp(-t-a/t)/(8*pi*pi*t*t)
        image_F.append(quad(kernel, 0., np.inf, epsabs=2e-17, epsrel=1e-11)[0])
        image_A.append(quad(lambda t: kernel(t)*(1/(2*t)+1/3), 0., np.inf,
                            epsabs=2e-17, epsrel=1e-11)[0])
    for q in exterior:
        z, mu = q['coupling'], q['mu']
        count = min(6, int(q['winding_terms']))
        topF, topA = sum(image_F[:count]), sum(image_A[:count])
        if z == 0:
            A = (.5-2*log(mu))/(192*pi*pi)+topA
            C = (1.5+2*log(mu))/(64*pi*pi)-3*topA
            F = (-1-2*log(mu))/(16*pi*pi)+topF
        else:
            A, C, F = 1/(1440*pi*pi), -1/(480*pi*pi), 1/(48*pi*pi)
        for key, value in [('azimuthal', A), ('radial', A), ('circle', C), ('wick', F)]:
            close(q[key], value, 'independent exterior proper-time integral', tol=4e-15)
    for z in xs:
        endpoint = ex[z, 1., 12]
        differences = [max(abs(ss[z, r][k]-endpoint[k]) for k in ('azimuthal', 'radial', 'circle'))
                       for r in (.975, .99, .995)]
        require(differences[0] > differences[1] > differences[2], 'approach to pointed exterior limit')

    zeros = read(folder, 'axis_radial_zero', 3, 'configuration coupling mu rho r residual_energy')
    index(zeros, 'configuration', [(0,), (1,), (2,)])
    for q in zeros:
        require(q['coupling'] == 0 and q['mu'] == 1, 'energy-zero prescription')
        close(q['r'], tanh(q['rho']), 'energy-zero coordinate')
        require(1 < q['rho'] < 1.5 and abs(q['residual_energy']) < 1e-9, 'numerical zero residual')
    require(np.ptp([q['rho'] for q in zeros]) < 2e-5, 'energy-zero cutoff control')
    summary = dict(rows=448, tables=9, max_stress_control_change=maximum,
                   max_independent_reference_error=largest_reference,
                   max_conservation_residual=largest_ward)
    print('Axis radial audit passed:', summary)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path('results'))
    audit(parser.parse_args().results)
