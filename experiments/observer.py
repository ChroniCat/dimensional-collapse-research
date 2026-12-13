"""Build an offline, equal-scale local-frame viewer directly from the fall tables."""
import argparse
import csv
import json
from pathlib import Path


def summary(folder, samples):
    """Two orthogonal projections. Every physical unit spans the same 107 pixels."""
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 734" width="1200" height="734">',
           '<title>无穷小自由粒子球的三个时刻，两个等比例视角</title>',
           '<rect width="1200" height="734" fill="#fafcfc"/>',
           '<g font-family="Noto Sans CJK SC, Microsoft YaHei, PingFang SC, sans-serif">']
    ink, gray = '#112e3d', '#516979'
    red, blue, teal = '#c94e28', '#315fbb', '#007a70'

    def label(x, y, word, size=16, color=gray, weight=400, anchor='middle'):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{color}" '
                   f'font-size="{size}" font-weight="{weight}">{word}</text>')

    def line(x1, y1, x2, y2, color='#d7e3e6', w=1):
        out.append(f'<path d="M{x1} {y1}L{x2} {y2}" stroke="{color}" stroke-width="{w}"/>')

    def circle(x, y, r, stroke, fill):
        out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="2"/>')

    label(32, 48, '粒子穿过彼此的一瞬', 30, ink, 700, 'start')
    label(33, 83, '初始紧致圆半径为 0.90。所有投影同尺度，虚线标出初始外轮廓。', 17, gray, 400, 'start')
    for i, (color, name) in enumerate(((red, '径向 X'), (teal, '方位向 Y'), (blue, '紧致向 Z'))):
        xx = 755+i*140
        line(xx, 56, xx+23, 56, color, 4)
        label(xx+32, 62, name, 17, color, 600, 'start')
    line(32, 106, 1168, 106)
    label(89, 278, '侧视', 21, ink, 700)
    label(89, 310, 'X × Z', 17)
    label(89, 537, '正视', 21, ink, 700)
    label(89, 569, 'Y × Z', 17)
    focus, = (s for s in samples if s[2] == 0)
    for i, (title, row) in enumerate(zip(('静止释放', '径向交叉', '抵达小半径区的阈值面'),
                                        (samples[0], focus, samples[-1]))):
        t, radius, X, Y, Z = row
        cx = 318+331*i
        label(cx, 141, title, 20, ink, 700)
        label(cx, 168, f'固有时 {t:.4f}    ·    圆半径 {radius:.4f}')
        for cy, scale, color in ((296, X, red), (552, Y, teal)):
            out.append(f'<circle cx="{cx}" cy="{cy}" r="107" fill="none" stroke="#b7c9d0" '
                       'stroke-width="1.4" stroke-dasharray="4 5"/>')
            dx, dz = 107*scale, 107*Z
            if dx:
                out.append(f'<ellipse cx="{cx}" cy="{cy}" rx="{abs(dx)}" ry="{dz}" '
                           'stroke-width="1.7" fill="#e2eff1" stroke="#507482"/>')
            line(cx, cy-dz, cx, cy+dz, blue, 2.7)
            line(cx-dx, cy, cx+dx, cy, color, 2.7)
            if cy == 296:
                circle(cx-dx, cy, 4.3, color, 'white')
                circle(cx+dx, cy, 4.3, color, color)
    line(32, 682, 1168, 682)
    label(600, 715, '橙色实心点和空心点标记同一对粒子。交叉时两点重合，随后左右互换。下排显示紧致方向仍有长度。', 17, ink)
    out.append('</g></svg>')
    (folder / 'fall.svg').write_text('\n'.join(out)+'\n', encoding='utf-8')


def run(folder):
    samples = {x: [] for x in ('0.5', '0.9', '0.99')}
    keys = ('proper', 'radius', 'radial', 'azimuthal', 'compact')
    for name in ('thick_fall', 'thick_focus'):
        with (folder / (name + '.csv')).open(encoding='utf-8') as fh:
            for row in csv.DictReader(fh):
                values = [float(row[k]) for k in keys]
                if name == 'thick_focus':
                    values[2] = 0.
                samples[row['initial']].append(values)
    for group in samples.values():
        group.sort()
        if len(group) != 102 or sum(r[2] == 0 for r in group) != 1:
            raise ValueError("Unexpected sample count")
    summary(folder, samples['0.9'])
    template = Path(__file__).with_name('observer.html').read_text(encoding='utf-8')
    (folder / 'fall.html').write_text(template.replace('__DATA__',
        json.dumps(samples, separators=(',', ':'))), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
