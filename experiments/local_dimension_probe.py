"""Finite-support endpoint signals, numerical controls and causal budgets."""
import argparse
import csv
from pathlib import Path

from solver.local_dimension_probe import (Protocol, diamond_bound, fourier_response,
                                         positive_position_response, robustness_budget,
                                         signal_bounds)


def save(path, rows):
    with path.open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def run(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    signals = []
    for delay in (7.1, 8., 10., 12., 16.):
        protocol = Protocol(delay=delay)
        bounds = signal_bounds(protocol)
        position = positive_position_response(protocol)
        for d in (3, 2):
            signals.append(dict(radius=protocol.radius, pulse_halfwidth=protocol.pulse_halfwidth,
                                separation=protocol.separation, delay=delay, **bounds,
                                position_response=position if d == 2 else 0.,
                                **fourier_response(d, protocol)))
    default = Protocol()
    fourier = [fourier_response(d, default, cutoff)
               for d in (3, 2) for cutoff in (16., 24., 32., 48., 64.)]
    reference = fourier_response(2, default)['response']
    position = []
    for radial, angular, temporal in ((4, 8, 4), (6, 12, 6), (8, 16, 8), (12, 24, 12)):
        value = positive_position_response(default, radial, angular, temporal)
        position.append(dict(radial_order=radial, angular_order=angular,
                             temporal_order=temporal, response=value,
                             fourier_reference=reference, absolute_difference=abs(value-reference)))
    budgets = [robustness_budget(default, eps, eps, potential)
               for eps in (0., .01, .02, .03, .04, .05)
               for potential in (0., 1e-5, 1e-4)]
    diamonds = [diamond_bound(default, absolute_start=start)
                for start in (0., 10., 100., 1000., 1e6)]
    tables = dict(signals=signals, fourier=fourier, position=position,
                  budgets=budgets, diamonds=diamonds)
    for name, table in tables.items():
        save(folder/('local_probe_'+name+'.csv'), table)
    print('Local endpoint probe tables:', {name: len(table) for name, table in tables.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
