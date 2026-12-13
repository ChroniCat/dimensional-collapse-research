"""Cross-check all round-four tables and the offline viewer without the solvers."""
import argparse
import csv
import json
from math import exp, sqrt, cos, sin, radians
from xml.etree import ElementTree
from pathlib import Path

import numpy as np

from validation import audit_falling, audit_modes
from validation.audit import require
from validation.audit_round3 import read, close, index


def sources(folder):
    fields = 'z t u w radius c dc K W Wt Wtt Vu A B tangent mix normal'
    wall = read(folder, 'source_wall', 201, 'b '+fields)
    cone = read(folder, 'source_cone', 65, 'v t3 a '+fields)
    index(wall, 'z')
    index(cone, 'v')
    for r in wall+cone:
        c, R, W, P = (r[k] for k in ('c', 'radius', 'W', 'Vu'))
        require(abs(c) < 1 and r['B'] > 0, 'curved path kinetic sign')
        close(R, exp(r['u']), 'curved radius')
        close(W, r['A']/R**2+r['B']/R**4, 'curved potential')
        close(P, c*r['Wt']+2*r['dc']*r['K'], 'turning correction', tol=2e-10)
        d = sqrt(1-c*c)
        close(c*c*r['tangent']+2*c*d*r['mix']+d*d*r['normal'],
              -4*W-3*P, 'curved Hessian', tol=1e-7)
    for key in fields.split():
        close(wall[-1][key], cone[0][key], 'matching '+key)
    require(21.14 < 1/wall[-1]['radius'] < 21.15, 'curved contrast')
    for r, s in zip(cone, reversed(cone)):
        close(r['radius'], s['radius'], 'cone reflection')
        close(r['Wt'], -s['Wt'], 'cone slope', tol=1e-9)
    trials = read(folder, 'source_trial', 6, 'c left right norm grad potential quotient')
    for row in trials:
        close(row['quotient'], (row['grad']+row['potential'])/row['norm'], 'trial')
    require(trials[-1]['c'] == .99 and trials[-1]['quotient'] < -900, 'trial sign')

    straight = read(folder, 'normal_wall', 221,
                    'z b radius u w A B W W1 W2 beta normal_mass2 geometric_term tangent_margin')
    index(straight, 'z')
    for r in straight:
        R, W, slope = r['radius'], r['W'], .9*r['W1']
        close(R, exp(r['u']), 'straight radius')
        close(.9*r['w'], sqrt(.19)*r['u'], 'straight path')
        close((r['b']**2+1)*r['z']**2, 1, 'coordinate')
        close(W, r['A']/R**2+r['B']/R**4, 'straight potential')
        close(-W-slope/2, r['beta'], 'winding')
        close(r['beta'], r['B']/R**4, 'kinetic')
        close(r['normal_mass2'], (-8*W-6*slope-.81*r['W2'])/.38, 'normal mass')
        require(min(r['beta'], r['normal_mass2'], r['geometric_term']) > 0
                and r['tangent_margin'] >= 0, 'straight positivity')
    require(22.19 < 1/straight[-1]['radius'] < 22.21, 'straight contrast')
    for name, cols, steps, tol in (
            ('source', 'rho ds theta scalar', (.004, .002, .001, .0005), 9.01e-10),
            ('normal', 'radial slice circle scalar', (.008, .004, .002, .001), 7e-10)):
        table = read(folder, name+'_checks', 44, 'z step '+cols)
        index(table, 'z step', ((z, h) for z in {r['z'] for r in table} for h in steps))
        for r in table:
            limit = tol if r['step'] == .001 else (2e-7 if name == 'source' else 8e-9)
            require(all(abs(r[k]) < limit for k in cols.split()), name+' 4D residuals')

    # Check eigenvalues by their trace and determinant, including the zero mode.
    m = 324/19
    with (folder/'normal_vacuum.csv').open(encoding='utf-8') as stream:
        spectrum = csv.DictReader(stream)
        require(spectrum.fieldnames == 'outer ell k lower upper bf_margin passes'.split(), 'spectrum')
        for outer in (1, .25, 1/6, 1/7, .125):
            for ell in range(11):
                row = next(spectrum)
                require(None not in row and int(row['ell']) == ell, 'harmonic')
                close(float(row['outer']), outer, 'period')
                close(float(row['k']), ell/outer, 'wave number')
                p = (ell/outer)**2
                lo, hi = float(row['lower']), float(row['upper'])
                close(lo+hi, 2*p+m+4, 'trace')
                close(lo*hi, p*(p+4-3*m), 'determinant', tol=1e-10)
                close(1+lo, float(row['bf_margin']), 'BF margin')
                require(lo <= hi and str(lo >= -1) == row['passes']
                        and (lo >= -1) == (p*p+(6-3*m)*p+m+5 >= 0), 'BF sign')
        require(next(spectrum, None) is None, 'extra harmonic')


def viewer(folder):
    page = (folder/'fracture.html').read_text(encoding='utf-8')
    require('__DATA__' not in page and '<script src=' not in page, 'viewer dependencies')
    data = json.loads(page.split('const d=', 1)[1].split(';', 1)[0])
    frames = audit_falling.rows(folder, 'normal_history', 208)
    events = audit_falling.rows(folder, 'normal_bonds', 216, ('break_1', 'break_2', 'break_20'))
    snapshots = audit_falling.rows(folder, 'normal_snapshots', 660)
    require(data['links'] == [[r['i'], r['j']] for r in events], 'viewer bond IDs')
    require(set(data['samples']) == {'0', '1', '2', '20'}, 'viewer materials')
    times = np.array(data['times'])
    require(times.shape == (52, 3), 'viewer time steps')
    points = np.array(data['points'])
    require(points.shape == (55, 5) and points.dtype.kind == 'i', 'viewer point map')
    for key, sample in data['samples'].items():
        omega = int(key)
        seq = [r for r in frames if r['omega'] == omega]
        ref = [[r[k] for k in ('proper', 'radius', 'p')] for r in seq]
        require(np.max(abs(times-ref)) < 1e-10, 'viewer clocks')
        expected = []
        if omega:
            for bond in events:
                t = bond['break_'+key]
                expected.append(52 if t is None else int(np.searchsorted(times[:, 0], t-1e-10)))
        require(sample['breaks'] == expected, 'viewer event indices')
        xyz = np.array(sample['xyz'])
        require(xyz.shape == (52, 13, 3) and xyz.dtype.kind == 'i', 'viewer octant')
        q = xyz[:, points[:, 0]]*points[:, 1:4]*1e-6
        require(np.array_equal(points[:, 4], np.rint(q[0, :, 1]*sqrt(2))), 'viewer layers')
        scales = np.sqrt((q*q).sum(axis=1)/48)
        reference = [[r[k] for k in ('radial', 'azimuthal', 'compact')] for r in seq]
        require(np.max(abs(scales-reference)) < 5.5e-7, 'viewer axis RMS')
        for i, stage in ((0, 'start'), (data['focus'], 'focus'), (51, 'end')):
            rows = [r for r in snapshots if r['omega'] == omega and r['stage'] == stage]
            for r in rows:
                require(max(abs(q[i, int(r['node'])]-[r[k] for k in 'xyz'])) < 5.1e-7,
                        'viewer checkpoint '+stage)


def figure(folder):
    # Recover all 330 projected positions, independently of SVG draw order.
    src = audit_falling.rows(folder, 'normal_snapshots', 660)
    tree = ElementTree.parse(folder/'fracture.svg')
    points = [c for c in tree.iter('{http://www.w3.org/2000/svg}circle') if c.get('r') == '4.6']
    require(len(points) == 330, 'figure nodes')
    for j, (stage, center) in enumerate(zip(('start', 'focus', 'end'), (330, 684, 1046))):
        pitch, yaw = (0, 0) if j == 1 else (radians(55), radians(12))
        projection = np.array([[cos(yaw), -sin(yaw), 0],
                               [-sin(yaw)*sin(pitch), -cos(yaw)*sin(pitch), -cos(pitch)]])
        for i, (omega, cy) in enumerate(((0, 291), (2, 604))):
            nodes = [r for r in src if r['omega'] == omega and r['stage'] == stage]
            offset = 55*(2*j+i)
            available = [(float(c.get('cx')), float(c.get('cy')))
                         for c in points[offset:offset+55]]
            for r in nodes:
                xp, yp = [center, cy]+44*projection@np.array([r[k] for k in 'xyz'])
                diff = [max(abs(x-xp), abs(y-yp)) for x, y in available]
                require(min(diff) <= .00501, 'figure projection')
                available.pop(int(np.argmin(diff)))


def audit(folder):
    sources(folder)
    audit_falling.audit(folder)
    audit_modes.audit(folder)
    viewer(folder)
    figure(folder)
    print('Round 4 passed, 18 tables (3122 rows) and 4 x 52 displayed frames, 6 projections')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, nargs='?', default=Path('results'))
    audit(parser.parse_args().folder)
