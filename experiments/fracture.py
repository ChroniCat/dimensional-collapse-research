"""An equal-scale viewer for 55 nodes falling on the straight-source wall."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np

from solver.falling_material import anchors, integrate
from solver.material import sphere


def pack(folder):
    net = sphere()
    seeds = np.rint(net.q0*np.sqrt(2)).astype(int)
    group = sorted(set(map(tuple, abs(seeds))))
    reps = np.array([next(i for i, r in enumerate(seeds) if tuple(r) == key) for key in group])
    ids = np.array([group.index(tuple(r)) for r in abs(seeds)])
    sign = np.sign(seeds)
    mapping = np.column_stack((ids, sign, seeds[:, 1])).tolist()
    ref = anchors(background="normal")
    focus = int(np.argmin([abs(s['radial']) for s in ref]))
    times = [[s['proper'], s['radius'], s['p']] for s in ref]
    with (folder / 'falling_normal_bonds.csv').open() as fh:
        bonds = list(csv.DictReader(fh))
    output = {}
    for omega in (0, 1, 2, 20):
        _, frames, _ = integrate(omega, .0005, .0025, background='normal')
        q = np.array([f['q'] for f in frames])
        values = np.rint(q[:, reps]*1e6).astype(int)
        if np.max(abs(q-values[:, ids]*sign*1e-6)) > 5.1e-7:
            raise ArithmeticError("Loss of reflection symmetry")
        broken = []
        if omega:
            for item in bonds:
                val = item['break_'+str(omega)]
                index = (next(i for i, row in enumerate(times)
                              if row[0] >= float(val)-1e-10) if val else len(times))
                broken.append(index)
        for i, row in enumerate(frames):
            if row['broken'] != sum(j <= i for j in broken):
                raise ArithmeticError("Frame/bond mismatch")
        output[str(omega)] = dict(xyz=values.tolist(), breaks=broken)
    return dict(samples=output, points=mapping, focus=focus, times=times,
                links=[[int(r['i']), int(r['j'])] for r in bonds])


def run(folder):
    data = pack(folder)
    text = Path(__file__).with_name('fracture.html').read_text(encoding='utf-8')
    (folder/'fracture.html').write_text(text.replace('__DATA__',
        json.dumps(data, separators=(',', ':'))), encoding='utf-8')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
