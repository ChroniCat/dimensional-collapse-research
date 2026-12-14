"""Joint round-seven audit, including the standalone page's embedded data.

The page is checked against the CSVs and against an independently reconstructed
integer FCC lattice. No page-builder or rendering function is imported. The
residence values are checked against the full-step residence table, not
reconstructed from the much coarser display frames.

The p=1 baseline uses the two fixed, committed round-six reference tables in
the repository's results directory. A reproduction directory needs only the
18 new round-seven tables and its generated page, not copies of old results.
"""
import argparse
import csv
from importlib import import_module
from itertools import combinations, product
import json
from math import isclose, isfinite, pi, sqrt
from pathlib import Path
import re

import numpy as np


POWERS = (.25, .5, 1., 1.01, 1.02, 2., 4., 8., 16.)
STEPS = (.0005, .00025, .000125)
SPACINGS = (.02, .01, .005, .001, .0001, .00001)
HISTORICAL_REFERENCE = Path(__file__).resolve().parents[1]/'results'


def table(folder, name):
    with (Path(folder)/('axis_'+name+'.csv')).open(encoding='utf8', newline='') as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames), name+' header'
        rows = list(reader)
        assert rows, name+' empty table'
        for row in rows:
            assert None not in row and None not in row.values(), name+' record width'
            assert all(value != '' for value in row.values()), name+' missing value'
        return rows


def close(actual, expected, name, *, tol=1e-11, rel=5e-10):
    assert isfinite(actual) and isfinite(expected), name+' nonfinite value'
    assert isclose(actual, expected, rel_tol=rel, abs_tol=tol), \
        f'{name}: {actual} != {expected}'


def unique(rows, keys, convert=float):
    found = {tuple(convert(row[k]) for k in keys): row for row in rows}
    assert len(found) == len(rows), 'duplicate rows: '+','.join(keys)
    return found


def graph(edges, count=55):
    """Connected components from the displayed edge list, using union-find."""
    parent = list(range(count))
    def representative(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i, j in edges:
        parent[representative(j)] = representative(i)
    sizes = {}
    for i in range(count):
        root = representative(i)
        sizes[root] = sizes.get(root, 0)+1
    return len(sizes), max(sizes.values())


def baseline(folder, reference=HISTORICAL_REFERENCE):
    """The p=1 model reproduces the previous law and matched omega=.5 run.

    New records are read from folder. The material_summary/material_residence
    tables come from the fixed historical reference directory, which defaults
    to the repository's committed results. Missing reference data is an error.
    The adaptive contact clock differs from round six, so compare within
    observed step-refinement tolerances. Old min_x/min_y are per-axis minima
    over the full history, not the coordinates of the new minimum event.
    """
    laws = [r for r in table(folder, 'contact_laws') if float(r['power']) == 1.]
    assert len(laws) == 9, 'p=1 law coverage'
    for row in laws:
        d = float(row['distance'])
        close(float(row['potential']), (d-1)**2/(2*d), 'p=1 original potential')
        close(float(row['repulsion']), (d**-2-1)/2, 'p=1 original repulsion')
        close(float(row['curvature']), d**-3, 'p=1 original curvature')
    current = [r for r in table(folder, 'contact_summary')
               if float(r['power']) == 1. and r['control'] == 'main']
    previous = [r for r in table(reference, 'material_summary')
                if float(r['omega']) == .5 and r['control'] == 'main']
    current, previous = unique(current, ('step',)), unique(previous, ('step',))
    assert set(current) == set(previous) == {(h,) for h in STEPS}, 'p=1 baseline step grid'
    new_dwell = [r for r in table(folder, 'contact_residence')
                 if float(r['power']) == 1. and r['control'] == 'main']
    old_dwell = [r for r in table(reference, 'material_residence')
                 if float(r['omega']) == .5 and r['control'] == 'main']
    new_dwell, old_dwell = unique(new_dwell, ('step', 'threshold')), unique(old_dwell, ('step', 'threshold'))
    assert set(new_dwell) == set(old_dwell) == set(product(STEPS, (.01, .05, .1, .2, .5))), \
        'p=1 baseline threshold grid'
    for h in STEPS:
        a, b = current[h,], previous[h,]
        assert float(a['omega']) == .5, 'p=1 baseline stiffness'
        close(float(a['minimum']), float(b['minimum']), 'p=1 minimum', tol=3e-7)
        close(float(a['at_minimum']), float(b['at_minimum']), 'p=1 minimum time', tol=2e-4)
        for k in ('focus_x', 'focus_y', 'focus_z'):
            close(float(a[k]), float(b[k]), 'p=1 '+k, tol=1e-8)
        for k in ('end_x', 'end_y', 'end_z'):
            close(float(a[k]), float(b[k]), 'p=1 '+k, tol=3e-6)
        for new, old in [('broken_focus', 'broken_focus'), ('broken_end', 'broken'),
                         ('components_end', 'components'), ('largest_end', 'largest')]:
            assert float(a[new]) == float(b[old]), 'p=1 graph '+new
        for e in (.01, .05, .1, .2, .5):
            for k in ('one', 'two', 'three'):
                close(float(new_dwell[h, e][k]), float(old_dwell[h, e][k]),
                      'p=1 threshold duration '+k, tol=2e-6)
    print('Round-six p=1 baseline passed: law, three step sizes, and five thresholds')


def page(folder):
    folder = Path(folder)
    html = (folder/'axis_round7.html').read_text(encoding='utf8')
    marker = 'const DATA='
    assert html.count(marker) == 1 and '__DATA__' not in html, 'page embedded payload'
    def object_pairs(pairs):
        result = dict(pairs)
        assert len(result) == len(pairs), 'duplicate JSON key'
        return result
    def bad_number(value):
        raise AssertionError('nonfinite JSON number: '+value)
    payload = html.split(marker, 1)[1].lstrip()
    data, end = json.JSONDecoder(object_pairs_hook=object_pairs,
                                 parse_constant=bad_number).raw_decode(payload)
    assert payload[end:].lstrip().startswith(';'), 'page payload termination'
    assert set(data) == {'cases', 'layers', 'quantum', 'finite'}, 'page data schema'
    def finite_numbers(value):
        if isinstance(value, dict):
            for child in value.values():
                finite_numbers(child)
        elif isinstance(value, list):
            for child in value:
                finite_numbers(child)
        else:
            assert type(value) in (int, float) and isfinite(value), 'page finite numeric data only'
    finite_numbers(data)
    assert re.search(r'\bbaseline\s*=\s*DATA\.cases\.find\(\s*(\w+)\s*=>\s*\1\.p\s*===\s*1\s*\)', html), \
        'displayed reference must select p=1'

    # Independent integer construction, including node order and layer labels.
    labels = [q for q in product(range(-3, 4), repeat=3)
              if sum(q) % 2 == 0 and sum(x*x for x in q) <= 9]
    assert len(labels) == 55, 'FCC node count'
    layers = [0 if sum(x*x for x in q)/9 < .52**2 else
              1 if sum(x*x for x in q)/9 < .78**2 else 2 for q in labels]
    assert all(type(x) is int for x in data['layers']) and data['layers'] == layers, \
        'page independent layer identities'
    original = {(i, j) for i, j in combinations(range(55), 2)
                if sum((x-y)**2 for x, y in zip(labels[i], labels[j])) == 2}
    assert len(original) == 216, 'FCC original edge count'

    cases = data['cases']
    assert isinstance(cases, list) and [c['p'] for c in cases] == list(POWERS), 'nine ordered contact powers'
    assert sum(c['p'] == 1 for c in cases) == 1, 'unique p=1 reference'
    summary = [r for r in table(folder, 'contact_summary')
               if r['control'] == 'main' and float(r['step']) == .00025]
    summaries = unique(summary, ('power',))
    assert set(summaries) == {(p,) for p in POWERS}, 'main comparison grid'
    history = table(folder, 'contact_history')
    nodes = unique(table(folder, 'contact_points'), ('power', 'frame', 'node'))
    links = table(folder, 'contact_links')
    residences = [r for r in table(folder, 'contact_residence')
                  if r['control'] == 'main' and float(r['step']) == .00025 and float(r['threshold']) == .05]
    residence = unique(residences, ('power',))
    assert set(residence) == {(p,) for p in POWERS}, 'page threshold grid'
    for case in cases:
        assert set(case) == {'p', 't', 'axes', 'minimum', 'broken', 'groups', 'largest', 'q', 'edges', 'duration'}, \
            'page material schema'
        assert all(type(case[k]) is int for k in ('broken', 'groups', 'largest')), 'page graph integer counts'
        p = case['p']
        frames = [r for r in history if float(r['power']) == p]
        assert frames, 'missing material history'
        minimum = min(frames, key=lambda r: float(r['smallest']))
        frame, t = int(minimum['frame']), float(minimum['proper'])
        assert int(minimum['snapshot']) == 1, 'minimum must have a node snapshot'
        assert case['t'] == t == float(summaries[p,]['at_minimum']), 'page minimum clock'
        assert case['minimum'] == float(minimum['smallest']) == float(summaries[p,]['minimum']), \
            'page recorded minimum'
        assert case['axes'] == [float(minimum[k]) for k in ('x', 'y', 'z')], 'page three axes'
        recorded = [[float(nodes[p, frame, i][k]) for k in ('x', 'y', 'z')] for i in range(55)]
        assert case['q'] == recorded, 'page all 55 node coordinates'
        q = np.asarray(case['q'], dtype=float)
        assert q.shape == (55, 3) and np.isfinite(q).all(), 'page coordinate shape and finiteness'
        assert np.max(abs(q.mean(axis=0))) < 2e-11, 'page centre of mass'
        covariance = (q-q.mean(axis=0)).T@(q-q.mean(axis=0))/48
        assert np.max(abs(covariance-np.diag(np.diag(covariance)))) < 2e-10, 'page reflection covariance'
        for actual, expected in zip(case['axes'], np.sqrt(np.diag(covariance))):
            close(actual, float(expected), 'page coordinate-derived scale', tol=2e-10)
        close(case['minimum'], float(sqrt(max(0., np.linalg.eigvalsh(covariance)[0]))),
              'page coordinate-derived minimum', tol=2e-10)

        pair_rows = [r for r in links if float(r['power']) == p]
        times = {(int(r['i']), int(r['j'])): float(r['broken_at']) for r in pair_rows}
        assert len(times) == len(pair_rows) == 216 and set(times) == original, 'page original bond identities'
        # These saved minima are separated from every break by >1e-9. No
        # rendering tolerance or convention for a simultaneous event is needed.
        assert all(b < 0 or abs(b-t) > 1e-9 for b in times.values()), 'ambiguous minimum/break ordering'
        live = {edge for edge, broken in times.items() if broken < 0 or broken > t}
        shown = case['edges']
        assert all(isinstance(e, list) and len(e) == 2 and
                   all(type(i) is int for i in e) for e in shown), 'page edge schema'
        shown_set = {tuple(e) for e in shown}
        assert len(shown_set) == len(shown) and shown_set == live, 'page surviving edge set'
        groups, largest = graph(shown)
        assert (case['groups'], case['largest']) == (groups, largest), 'page independent connectivity'
        assert case['broken'] == 216-len(live), 'page broken edge count'
        assert [case[k] for k in ('broken', 'groups', 'largest')] == \
            [int(minimum[k]) for k in ('broken', 'components', 'largest')], 'page history graph'
        assert [case[k] for k in ('broken', 'groups', 'largest')] == \
            [int(summaries[p,][k]) for k in ('broken_min', 'components_min', 'largest_min')], 'page summary graph'
        dwell = residence[p,]
        assert case['duration'] == float(dwell['connected_two']), 'page connected 5% duration'
        assert 0 <= case['duration'] <= float(dwell['two'])+1e-12 <= pi+1e-12, 'page duration subset'
        if case['duration']:
            assert float(dwell['first']) <= t <= float(dwell['last']), 'thin event in threshold interval'
            assert case['minimum'] < .05, 'positive threshold interval must contain a thin minimum'
        else:
            assert case['minimum'] >= .05, 'computed nine-case zero-window consistency'

    for name, key, count in [('minimal_stress', 'quantum', 6), ('sync_minimum', 'finite', 6)]:
        csv_rows = table(folder, name)
        expected = [{k: float(v) for k, v in row.items()} for row in csv_rows]
        assert len(data[key]) == len(expected) == count, 'page '+key+' row count'
        assert data[key] == expected, 'page complete '+key+' CSV values'
        assert all(isfinite(v) for row in data[key] for v in row.values()), 'page finite '+key+' numbers'
    quantum_keys = {(0 if abs(row['coupling']) < 1e-12 else 1, row['mu']) for row in data['quantum']}
    assert quantum_keys == set(product((0, 1), (.5, 1., 2.))), 'page two fields and three scales'
    assert all(min(abs(row['coupling']), abs(row['coupling']-1/6)) < 1e-12
               for row in data['quantum']), 'page physical coupling labels'
    assert [row['spacing'] for row in data['finite']] == list(SPACINGS), 'page finite-cloud spacing grid'
    print('Offline payload passed: 9 contact minima (495 nodes), live graphs, 6 stresses and 6 finite-cloud minima')


def audit(folder):
    folder = Path(folder)
    modules = ('audit_axis_sync', 'audit_axis_minimal', 'audit_axis_contact', 'audit_axis_exceptional')
    try:
        auditors = [import_module('validation.'+name) for name in modules]
        for module in auditors:
            module.audit(folder)
        baseline(folder, reference=HISTORICAL_REFERENCE)
        page(folder)
    except (ValueError, KeyError, IndexError, TypeError, OSError, ImportError) as error:
        raise AssertionError('Round-seven audit failed: '+str(error)) from error
    print('Round 7 passed: four route audits, the p=1 baseline and the standalone page')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder', type=Path, default=Path('results'), nargs='?')
    audit(cli.parse_args().folder)
