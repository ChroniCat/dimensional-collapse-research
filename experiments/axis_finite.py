"""Finite-size Fermi synchronization at the regular-axis focus."""
import argparse
from pathlib import Path
from solver.material import sphere
from solver.axis_finite import cloud, asymptotics
from experiments.run import write


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    labels = sphere().q0
    coef = asymptotics(labels)
    rows, nodes = [], []
    for a in (.04, .02, .01, .005, .001, .0001, .00001, .000001):
        f = cloud(labels, a)
        X, Y, Z = f['principal']
        rows.append(dict(spacing=a, X=X, Y=Y, Z=Z,
                         X_over_a=X/a, Z_over_a2=Z/a**2,
                         predicted_X=coef[0], predicted_Y=coef[1], predicted_Z=coef[2],
                         max_time_offset=max(f['delta']), orthogonality=f['residual']))
        if a in (.01, .00001):
            nodes.extend(dict(spacing=a, node=i, label_x=v[0], label_y=v[1], label_z=v[2],
                              p0=f['start'][i,0], q0=f['start'][i,1], phi0=f['start'][i,2],
                              x=f['q'][i,0], y=f['q'][i,1], z=f['q'][i,2],
                              time_offset=f['delta'][i]) for i, v in enumerate(labels))
    write(folder, 'axis_finite', rows)
    write(folder, 'axis_finite_nodes', nodes)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
