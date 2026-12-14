"""Endpoint target-space spectral and low-energy observables."""
import argparse
import csv
from pathlib import Path

from solver.string_target_probe import heat_probe, integrated_states
from solver.worldsheet_quench_bounds import response


def save(path, rows):
    with path.open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def run(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    ratios = (.0625, .125, .25, .5, 1., 2., 4., 8., 12., 16., 20., 24., 32., 48., 64.)
    energies = (.025, .05, .1, .15, .2, .24, .26, .3, .4, .5)
    heat = [heat_probe(d, 16*a) for d in (3, 2) for a in ratios]
    states = [integrated_states(d, E) for d in (3, 2) for E in energies]
    worldsheet = [response(gamma*x,gamma,n) for gamma in (.25,1.,3.)
                  for n in (0,1,4,12) for x in (3.,10.,30.)]
    save(folder/'string_target_heat.csv', heat)
    save(folder/'string_target_states.csv', states)
    save(folder/'string_target_worldsheet.csv', worldsheet)
    print('Endpoint and worldsheet tables:',
          dict(heat=len(heat),states=len(states),worldsheet=len(worldsheet)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
