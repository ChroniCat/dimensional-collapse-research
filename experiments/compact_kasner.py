"""Generate the compact Kasner/free-scalar geometric-collapse diagnostics."""
import argparse
import csv
from fractions import Fraction as F
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from solver import compact_kasner as ck


def write(folder, name, rows):
    rows = list(rows)
    with (Path(folder)/('compact_kasner_'+name+'.csv')).open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def run(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    history, thresholds, region, probe = [], [], [], []
    for case, q in enumerate((F(1, 3), F(1, 5), F(1, 10))):
        p, amplitude = ck.scalar_power(q)
        # All three end at the same u=100, but at different physical times.
        times = np.logspace(0., 2/float(q), 61)
        for frame, t in enumerate(times):
            row = dict(case=case, frame=frame, **ck.power_law_geometry(t, p, q),
                       scalar_amplitude=amplitude, diffusion_time=.01,
                       ball_radius=.1)
            row.update(ck.frozen_heat(row['b'], .01))
            row.update(ball_volume=ck.ball_volume(row['b'], .1),
                       volume_dimension=ck.volume_dimension(row['b'], .1))
            history.append(row)
        for sigma in (.0001, .01, 1.):
            for leakage in (.01, .000001):
                t = ck.heat_threshold_time(q, 1., sigma, leakage)
                thresholds.append(dict(case=case, p=float(p), q=float(q), diffusion_time=sigma,
                    leakage=leakage, time_heat_threshold=t,
                    radius_at_heat_threshold=t**(-float(q)),
                    time_spectral_001=max(1., (9/sigma)**(1/(2*float(q)))),
                    ball_radius=sqrt(sigma), volume_excess=leakage,
                    time_volume_threshold=ck.volume_threshold_time(q, 1., sqrt(sigma), leakage)))
    for k in range(1, 25):
        region.append(ck.nec_region(F(k, 60)))
    # Test-component diagnostics on the fixed VACUUM metric, not re-solved
    # Einstein evolution: compact radiation, planar radiation, pressureless dust.
    for kind, exponent in enumerate((F(4, 3), F(1, 3), F(1))):
        for load in (1e-12, 1e-8, 1e-4):
            t = load**(-1/float(exponent))
            probe.append(dict(kind=kind, initial_relative_load=load,
                ratio_power=float(exponent), estimated_backreaction_time=t,
                radius_at_estimate=t**(-1/3), gap_at_estimate=t**(1/3),
                fixed_background_probe=1))
    counts = {name: write(folder, name, rows) for name, rows in
              [('history', history), ('thresholds', thresholds), ('nec', region), ('probe', probe)]}
    print('Compact Kasner:', counts, 'total', sum(counts.values()), flush=True)
    return counts


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
