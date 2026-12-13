"""Deterministic true-scale SVG projections of the computed vacuum tracer cloud."""

import argparse
import csv
from pathlib import Path

import numpy as np

INK, DARK, MUTED, GRID = "#19334a", "#102c42", "#4d667c", "#d8e3eb"
COLORS = ["#c74b16", "#147e75", "#5a8ecd"]


def plot(folder):
    with (folder / "pulse_cloud.csv").open(encoding="utf-8") as stream:
        rows = [{k:float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    with (folder / "pulse_cloud_points.csv").open(encoding="utf-8") as stream:
        points = [{k:float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    o = ['<svg xmlns="http://www.w3.org/2000/svg" width="1320" height="982" viewBox="0 0 1320 982">',
         '<title>圆柱引力波中 512 个自由粒子的等比例投影</title>',
         '<rect width="1320" height="982" fill="#fcfdff"/>',
         '<g font-family="Noto Sans CJK SC, Microsoft YaHei, PingFang SC, sans-serif">']

    def label(x, y, txt, size=18, color=INK, weight=400, anchor="start"):
        o.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" '
                 f'font-weight="{weight}" text-anchor="{anchor}">{txt}</text>')

    def line(x1, y1, x2, y2, color=GRID, width=1):
        o.append(f'<path d="M{x1} {y1}L{x2} {y2}" stroke="{color}" stroke-width="{width}"/>')

    label(42, 56, "一团粒子在圆柱引力波中如何变形？", 32, DARK, 700)
    label(44, 94, "512 个自由粒子  /  真空解  /  圆周方向预先周期化  /  全图保持相同长度比例", 18, MUTED)
    for k, name in enumerate(("初始内层", "初始中层", "初始外层")):
        x = 868 + 142*k
        o.append(f'<circle cx="{x}" cy="81" r="6" fill="{COLORS[k]}"/>')
        label(x+14, 88, name, 17)
    line(42, 118, 1278, 118)
    label(42, 189, "侧视", 21, DARK, 700)
    label(42, 218, "纵轴为", 15, MUTED)
    label(42, 240, "局部弧长", 15, MUTED)
    label(42, 374, "俯视", 21, DARK, 700)
    label(42, 403, "径向取", 15, MUTED)
    label(42, 425, "固有距离", 15, MUTED)
    label(42, 771, "厚宽比", 19, DARK, 700)
    for cx, i, name in [(305, 0, "初始    t = −5"), (699, 100, "脉冲聚焦    t = 0"),
                        (1093, 200, "脉冲外传    t = 5")]:
        label(cx, 158, name, 21, DARK, 700, "middle")
        frame = [q for q in points if q["t"] == rows[i]["t"]]
        if len(frame) != 512:
            raise ValueError("Incomplete set of cloud tracers")
        X, Y, arc, tags = [np.array([q[k] for q in frame])
                           for k in ("transverse", "transverse_y", "arc", "layer")]
        for cy, h, vertical in ((247, 70, arc), (537, 184, Y)):
            w = 184
            o.append(f'<rect x="{cx-w}" y="{cy-h}" width="{2*w}" height="{2*h}" '
                     'fill="#f3f7fb" stroke="#d7e1e9"/>')
            for offset in range(-4, 5, 2):
                xx = cx+offset*42
                line(xx, cy-h, xx, cy+h)
                if abs(offset*42) <= h:
                    yy = cy+offset*42
                    line(cx-w, yy, cx+w, yy)
            for layer in (2, 1, 0):
                mask = tags == layer
                coords = [(cx+42*x, cy-42*y) for x, y in zip(X[mask], vertical[mask])]
                if any(abs(x-cx)>w or abs(y-cy)>h for x, y in coords):
                    raise ValueError("Frame clipped")
                path = "".join(f"M{x:.2f},{y:.2f}h.01" for x, y in coords)
                o.append(f'<path d="{path}" stroke="{COLORS[layer]}" stroke-linecap="round" '
                         'stroke-width="3.6" fill="none" opacity=".84"/>')
        label(cx, 775, f'{rows[i]["ratio"]:.5f}', 28, DARK, 700, "middle")
        label(cx, 812, '圆周尺度  %.4f     横向尺度  %.4f' %
              (rows[i]["rms_arc"], rows[i]["rms_plane"]), 16, MUTED, 400, "middle")
    line(43, 846, 1277, 846)
    line(45, 883, 129, 883, INK, 3)
    for x in (45, 129):
        line(x, 876, x, 890, INK, 2)
    label(143, 890, "2 个长度单位", 16)
    label(321, 890, "颜色跟随同一批粒子。各帧均采用相同的横纵比例，圆点大小只为便于辨认。", 18)
    label(44, 939, "厚宽比按均方根尺度计算。侧视图将各位置的局部弧长并列显示，不能视为整个弯曲空间的等距展开。", 17, MUTED)
    o.append("</g></svg>")
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "cloud.svg").write_text("\n".join(o)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    plot(parser.parse_args().output)
