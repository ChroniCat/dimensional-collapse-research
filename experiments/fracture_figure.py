"""Render equal-scale orthographic projections of the two-scalar wall experiment."""
import argparse
import csv
from math import cos, sin, radians
from pathlib import Path

INK, GRAY, GRID = "#eef5fb", "#a9c7d5", "#304f5d"
COLORS = ["#57a6f9", "#67d4d9", "#f0ebcd", "#ffbe67", "#f28264"]
SCALE = 44


def run(folder):
    def read(name):
        with (folder / f"falling_normal_{name}.csv").open(encoding="utf-8") as stream:
            return list(csv.DictReader(stream))

    snapshots, history, bonds = map(read, ("snapshots", "history", "bonds"))

    def points(w, stage):
        rows = [s for s in snapshots if s["omega"] == w and s["stage"] == stage]
        if [int(r["node"]) for r in rows] != list(range(55)):
            raise ValueError("Expect 55 ordered positions per frame")
        return [tuple(float(r[k]) for k in "xyz") for r in rows]

    initial = points("0", "start")
    planes = sorted({p[1] for p in initial})
    layer = [planes.index(p[1]) for p in initial]
    free, solid = [[r for r in history if r["omega"] == w] for w in ("0", "2")]
    focus = min(range(len(free)), key=lambda i: float(free[i]["radial"]))
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1260" height="880" viewBox="0 0 1260 880">',
           '<title>自由粒子与晶格在相同厚壁几何中的形变</title>',
           '<rect width="1260" height="880" fill="#0e2531"/>',
           '<g font-family="Noto Sans CJK SC, Microsoft YaHei, PingFang SC, sans-serif">']

    def text(x, y, msg, size=17, color=GRAY, weight=400, anchor="middle"):
        svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" '
                   f'font-weight="{weight}" text-anchor="{anchor}">{msg}</text>')

    def line(x1, y1, x2, y2, color=GRID, width=1):
        svg.append(f'<path d="M{x1} {y1}L{x2} {y2}" stroke="{color}" stroke-width="{width}"/>')

    text(34, 51, "同样的自由落体，不同的形变", 30, INK, 700, "start")
    text(35, 87, "双标量厚壁　 /　55 个初始位置　 /　六幅图共用同一长度比例", 17, GRAY, 400, "start")
    text(851, 49, "初始方位晶面", 17, GRAY, 400, "start")
    for k, color in enumerate(COLORS):
        svg.append(f'<circle cx="{990+35*k}" cy="43" r="7" fill="{color}"/>')
    text(851, 85, "最近邻间距", 16, GRAY, 400, "start")
    line(960, 79, 960+SCALE, 79, INK, 2)
    for x in (960, 960+SCALE):
        line(x, 74, x, 84, INK, 2)
    text(1020, 85, "连线为保留的键", 16, GRAY, 400, "start")
    for y in (111, 179, 444, 794):
        line(32, y, 1228, y)
    for x in (154, 506, 863):
        line(x, 128, x, 776)
    for i, (name, label) in enumerate((("自由粒子", "无内力"), ("三层晶格", "ω = 2"))):
        text(85, 297+303*i, name, 21, INK, 600)
        text(85, 330+303*i, label, 17)
    for j, (title, stage, idx, cx) in enumerate(zip(
            ("静止释放", "自由粒子径向交叉", "抵达小半径区"),
            ("start", "focus", "end"), (0, focus, -1), (330, 684, 1046))):
        sample = free[idx]
        time, radius = float(sample["proper"]), float(sample["radius"])
        text(cx, 141, title, 21, INK, 600)
        text(cx, 168, f"固有时 {time:.4f}   ·   圆半径比 {radius:.4f}", 16)
        phi = radians(0 if j == 1 else 55)
        yaw = radians(0 if j == 1 else 12)
        for w, cy, seq in (("0", 291, free), ("2", 604, solid)):
            xyz = points(w, stage)
            rotated = [(x*cos(yaw)-y*sin(yaw), x*sin(yaw)+y*cos(yaw), z)
                       for x, y, z in xyz]
            projected = [(cx+SCALE*x, cy-SCALE*(y*sin(phi)+z*cos(phi)),
                          y*cos(phi)-z*sin(phi)) for x, y, z in rotated]
            svg.append(f'<circle cx="{cx}" cy="{cy}" r="{2*SCALE}" fill="none" '
                       'stroke="#44616f" stroke-width="1.2" stroke-dasharray="3 5"/>')
            if w == "2":
                strokes = [[] for _ in range(6)]
                count = 0
                for edge in bonds:
                    if edge["break_2"] and float(edge["break_2"]) <= time:
                        count += 1
                        continue
                    a, b = int(edge["i"]), int(edge["j"])
                    x, y, _ = projected[a]
                    xx, yy, _ = projected[b]
                    slot = layer[a]+1 if layer[a] == layer[b] else 0
                    strokes[slot].append(f"M{x:.2f} {y:.2f}L{xx:.2f} {yy:.2f}")
                if count != int(seq[idx]["broken"]):
                    raise ValueError("Missed bond event")
                for k, paths in enumerate(strokes):
                    if paths:
                        color = COLORS[k-1] if k else "#92afbd"
                        width, opacity = (1.7, .87) if k else (1.15, .52)
                        svg.append(f'<path d="{"".join(paths)}" fill="none" stroke="{color}" '
                                   f'stroke-opacity="{opacity}" stroke-width="{width}"/>')
            svg.append('<g stroke="#0e2531" stroke-width=".8">')
            for n, (x, y, depth) in sorted(enumerate(projected), key=lambda p: -p[1][2]):
                svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.6" fill="{COLORS[layer[n]]}"/>')
            svg.append('</g>')
            r = seq[idx]
            if w == "0":
                label = "相同初始点" if j == 0 else ("径向间距归零" if j == 1 else "径向两侧已互换")
                text(cx, 421, label, 18, INK)
            else:
                label = f'断键 {r["broken"]} / {len(bonds)}   ·   连通块 {r["components"]}'
                text(cx, 772, label, 18, INK)
    text(35, 830, "中列沿方位向 Y 观察，横向为径向 X，纵向为紧致向 Z。左右两列从同一斜角观察，便于辨认晶面。", 17, GRAY, 400, "start")
    text(35, 860, "虚线圆为初始外轮廓。点的大小仅为标记，投影重叠时会互相遮挡。五种颜色标记晶面，材料按初始半径分三层。", 17, GRAY, 400, "start")
    svg.append("</g></svg>")
    (folder / "fracture.svg").write_text("\n".join(svg)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
