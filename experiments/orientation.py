"""Compare lattice directions, particle counts, symmetry breaking and time steps."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from experiments.run import write
from solver.orientation import measure

SNAP = (0, 10, 21.508, 21.512, 22.5, 26.860, 26.864, 27.5, 30, 37.5, 45)
EXTRA = (21.508, 21.512, 26.860, 26.864)


def cases():
    for step in (.0005, .001, .00025):
        for angle in (*EXTRA, *(i*1.25 for i in range(37))):
            yield angle, 3, 0., 0, step
        for size in (4, 5):
            for angle in (0., 22.5, 45.):
                yield angle, size, 0., 0, step
        if step <= .0005:
            for angle in (0., 21.51, 26.862, 45.):
                for seed in range(100, 108):
                    yield angle, 3, .01, seed, step


def single(case):
    angle, size, kick, seed, step = case
    row, data = measure(*case)
    keep = step == .0005 and kick == 0 and (angle == 0 or (size == 3 and angle in SNAP))
    return row, data if keep else None


def run(folder, jobs=4):
    folder.mkdir(parents=True, exist_ok=True)
    rows, points, edges = [], [], []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for row, raw in pool.map(single, cases()):
            rows.append(row)
            if len(rows) % 25 == 0:
                print('Orientation runs', len(rows), flush=True)
            if raw is not None:
                x, plane, labels, ii, jj, live, clocks = raw
                key = dict(size=row['size'], angle=row['angle'])
                for k, pos in enumerate(x):
                    points.append(dict(**key, node=k, plane=plane[k], x=pos[0], y=pos[1],
                                       z=pos[2], group=labels[k]))
                for i, j, keep in zip(ii, jj, live):
                    edges.append(dict(**key, i=i, j=j, live=int(keep)))
    write(folder, 'orient_scan', rows)
    write(folder, 'orient_points', points)
    write(folder, 'orient_links', edges)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    run(args.output, args.jobs)
