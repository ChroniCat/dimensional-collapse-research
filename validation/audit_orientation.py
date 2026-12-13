"""Rebuild initial FCC graphs and verify the direction study without the solver."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np

from validation.audit import require
from validation.audit_round3 import close, index, read


def reconstruct(size, coords, bonds, row):
    ids = list(range(-size, size+1))
    pts = [v for v in product(ids, repeat=3) if sum(v)%2 == 0 and sum(a*a for a in v) <= size**2]
    n = len(pts)
    expected = {(i, j) for i in range(n) for j in range(i+1, n)
                if sum((a-b)**2 for a, b in zip(pts[i], pts[j])) == 2}
    by_edge = index(bonds, 'i j', expected)
    by_node = {k: r for (k,), r in index(coords, 'node', [(k,) for k in range(n)]).items()}
    for k, v in enumerate(pts):
        require(by_node[k]['plane'] == v[1], 'initial plane')
    edges, missing, bridges = {k: set() for k in range(n)}, 0, 0
    for (i, j), r in by_edge.items():
        require(r['live'] in (0, 1), 'bond status')
        cross = pts[int(i)][1] != pts[int(j)][1]
        if r['live']:
            edges[i].add(j)
            edges[j].add(i)
            bridges += cross
        else:
            missing += not cross
    sizes, seen = [], set()
    for root in range(n):
        if root in seen:
            continue
        todo, members = {root}, set()
        while todo:
            a = todo.pop()
            members.add(a)
            todo.update(edges[a]-members)
        require(all(by_node[i]['group'] == root for i in members), 'group ID')
        sizes.append(len(members))
        seen.update(members)
    for key, value in [('nodes', n), ('bonds', len(expected)), ('largest', max(sizes)),
                       ('components', len(sizes)), ('survive_y', bridges), ('broken_intra', missing),
                       ('broken', len(expected)-sum(map(len, edges.values()))//2)]:
        require(row[key] == value, key+' graph')
    xyz = np.array([[by_node[i][k] for k in 'xyz'] for i in range(n)])
    require(abs(xyz.mean(axis=0)).max() < 1e-11, 'centre')
    ref = np.sqrt(sum(p[0]**2 for p in pts)/2)
    smallest = np.linalg.svd(xyz-xyz.mean(axis=0), compute_uv=False)[-1]/ref
    close(row['smallest'], smallest, 'SVD of final coordinates')
    if size == 3 and row['angle'] == 22.5:
        require(sorted(sizes) == [9, 9, 37], 'merged centre')
        cross = {(i, j) for i in edges for j in edges[i] if i < j and pts[i][1] != pts[int(j)][1]}
        require(cross == {(17, 27), (27, 37)}, 'incident links')


def audit(folder):
    folder = Path(folder)
    fields = ('size angle kick seed step nodes bonds broken survive_y broken_intra components '
              'largest smallest at_min first_break min_gap max_speed max_extent centroid step_bound rel_error')
    rows = read(folder, 'orient_scan', 205, fields)
    steps = (.001, .0005, .00025)
    directions = [i*1.25 for i in range(37)]+[21.508, 21.512, 26.86, 26.864]
    specs = [(3, a, 0., 0) for a in directions]
    specs += [(n, a, 0., 0) for n in (4, 5) for a in (0, 22.5, 45)]
    specs += [(3, a, .01, seed) for a in (0, 21.51, 26.862, 45) for seed in range(100, 108)]
    grid = index(rows, 'size angle kick seed step',
                 [s+(h,) for s in specs for h in steps if not s[2] or h <= .0005])
    for r in rows:
        size = r['size']
        nodes, bonds = {3: (55, 216), 4: (141, 624), 5: (249, 1164)}[size]
        require((r['nodes'], r['bonds']) == (nodes, bonds), 'lattice size')
        require(2*bonds//3-r['survive_y']+r['broken_intra'] == r['broken'], 'plane counts')
        require(0 < r['first_break'] < r['at_min'] and 0 < r['smallest'] < 1, 'clock/width')
        close(r['at_min'], 2.470104182766, 'minimum at endpoint')
        require(.25 < r['min_gap'] <= 1 and 0 < r['max_speed'] < 100
                and 0 < r['max_extent'] < 7 and 0 <= r['centroid'] < 1e-11, 'scale bounds')
        require(0 < r['step_bound'] < .25 and 0 <= r['rel_error'] < 5e-5, 'step diagnosis')
    for spec in specs:
        seq = [grid[spec+(h,)] for h in steps if spec+(h,) in grid]
        for prev, cur in zip(seq, seq[1:]):
            for k in ('broken', 'survive_y', 'broken_intra', 'components', 'largest'):
                require(cur[k] == prev[k], f'{spec} {k} refinement')
            require(abs(prev['smallest']-cur['smallest']) < .0001, 'minimum convergence')
            require(abs(prev['first_break']-cur['first_break']) <= prev['step'], 'first bond time')
            require(cur['rel_error'] < .4*prev['rel_error'], 'energy closure')
    points = read(folder, 'orient_points', 995, 'size angle node plane x y z group')
    edges = read(folder, 'orient_links', 4164, 'size angle i j live')
    snapshots = {(3, a) for a in (0, 10, 21.508, 21.512, 22.5, 26.86, 26.864, 27.5, 30, 37.5, 45)}
    snapshots.update({(4, 0), (5, 0)})
    for rows0 in (points, edges):
        require({(r['size'], r['angle']) for r in rows0} == snapshots, 'snapshot grid')
    for size, a in sorted(snapshots):
        coords, bonds = [[r for r in table if (r['size'], r['angle']) == (size, a)]
                         for table in (points, edges)]
        reconstruct(size, coords, bonds, grid[size, a, 0, 0, .0005])
    print('Orientation checks passed, 205 runs and 13 complete final graphs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, nargs='?', default=Path('results'))
    audit(parser.parse_args().folder)
