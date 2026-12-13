"""Smooth axis and critical straight wall at fixed outer curvature units."""
import argparse
from math import log, pi
from pathlib import Path

from solver.axis import beam, orbit, probe
from solver.critical import comparison
from experiments.run import write


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    write(folder, 'critical_fall', (comparison(ex*log(10), x) for ex in range(4, 13)
                                    for x in (.01, .25, .81)))
    write(folder, 'axis_beam', ({**orbit((i/120)*pi), **beam((i/120)*pi)}
                               for i in range(121)))
    rows = []
    for ri in (.5, .9, .99):
        for v in (0., .001, .01, .1, .25, .5):
            omega = orbit(0., ri, v)['omega']
            for i in range(21):
                rows.append(dict(ri=ri, speed=v, **orbit(i*pi/(20*omega), ri, v)))
    write(folder, 'axis_orbit', rows)
    write(folder, 'axis_modes', (dict(j=j, n=n, mass=m, eigen=probe(0, j, n, m)[0],
                                      **{name: probe(r,j,n,m)[1] for name, r in
                                         zip(('axis', 'tiny', 'half'), (0., .001, .5))})
                                for m in (0., 1.) for j in range(5) for n in range(4)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
