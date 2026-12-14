"""Pack verified round-eight data into a standalone, offline research page."""
import argparse
import csv
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
import json
from pathlib import Path

from solver.material import sphere


def pack(folder):
    folder = Path(folder)

    def read(name, numeric=True):
        with (folder / ('axis_' + name + '.csv')).open(encoding='utf8') as stream:
            rows = list(csv.DictReader(stream))
        return [{k: float(v) for k, v in row.items()} for row in rows] if numeric else rows

    histories = read('optics_history')
    points = read('optics_points')
    frames = []
    for history in histories:
        index = int(history['frame'])
        nodes = sorted((r for r in points if int(r['frame']) == index), key=lambda r: r['node'])
        if [int(r['node']) for r in nodes] != list(range(55)):
            raise ValueError('Each optical frame requires all 55 nodes in the original order')
        frames.append(dict(history=history,
                           fermi=[[r[k] for k in ('fermi_x', 'fermi_y', 'fermi_z')] for r in nodes],
                           camera=[[r[k] for k in ('u', 'v')] for r in nodes],
                           times=[r['tau'] for r in nodes],
                           frequency=[r['frequency'] for r in nodes]))
    certificates = read('phase_certificate', False)
    for row in certificates:
        # A double would collapse the strict N=80 interval to one rounded point.
        # Preserve the exact outward decimal strings, and widen for the UI.
        row['display_lower'] = str(Decimal(row['det_lower']).quantize(
            Decimal('.000000000001'), rounding=ROUND_FLOOR))
        row['display_upper'] = str(Decimal(row['det_upper']).quantize(
            Decimal('.000000000001'), rounding=ROUND_CEILING))
    return dict(frames=frames, layers=sphere().layers.tolist(), focus=read('optics_focus'),
                slabs=read('constitutive_slab'), bounds=read('constitutive_bounds'),
                equilibria=read('constitutive_equilibria'), quantum=read('radial_stress'),
                fall=read('radial_fall'), certificates=certificates,
                charges=read('phase_charge'))


def run(folder):
    folder = Path(folder)
    template = Path(__file__).with_suffix('.html').read_text(encoding='utf8')
    previous = Path(__file__).with_name('axis_lab.html').read_text(encoding='utf8')
    style = previous.split('<style>', 1)[1].split('</style>', 1)[0]
    data = json.dumps(pack(folder), ensure_ascii=False, separators=(',', ':'), allow_nan=False)
    output = template.replace('__STYLE__', style).replace('__DATA__', data)
    (folder / 'axis_round8.html').write_text(output, encoding='utf8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
