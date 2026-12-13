"""Build a deterministic vector figure from the scan and re-integrated examples."""

import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from solver.dynamics import Initial, evolve, samples
from solver.geometry import Plane
from solver.scattering import predict

INK = "#172c40"
MUTED = "#4e657a"
BLUE = "#155bb8"
ORANGE = "#b64a18"
GRID = "#dbe3e9"


def plot(folder, preview=None):
    with (folder / "scan.csv").open(encoding="utf-8") as fp:
        grid = list(csv.DictReader(fp))
    mpl.rcParams.update({
        "svg.hashsalt": "M1", "svg.fonttype": "none", "font.family": "DejaVu Sans",
        "font.size": 11, "axes.spines.right": False, "axes.spines.top": False,
        "text.color": INK, "axes.labelcolor": MUTED, "axes.edgecolor": GRID,
        "ytick.color": MUTED, "xtick.color": MUTED, "axes.labelpad": 9,
    })
    fig, (a, b) = plt.subplots(1, 2, figsize=(13.2, 6.25))
    fig.subplots_adjust(left=.075, bottom=.20, top=.755, right=.975, wspace=.27)
    fig.text(.046, .913, "How fast must the front advance for a particle to cross?",
             fontweight="bold", fontsize=20)
    fig.text(.046, .856, "Single test particle     /     initial x = −8,  pₓ = 1,  pᵧ = 0"
             "     /     compact radius 1 → 0.05     /     c = m = 1",
             fontsize=11, color=MUTED)
    for ax, title in [(a, "A    Trajectories relative to the front  ·  J = 0.10"),
                      (b, "B    Scattering outcomes across the parameter grid")]:
        ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=15)
        ax.set_axisbelow(True)
        ax.grid(color=GRID, lw=.65, alpha=.65)
        ax.tick_params(length=0, pad=6, labelsize=10)
    a.axhspan(0, 11, color="#f1f6fb", zorder=-3)
    a.axhline(0, color=MUTED, lw=.95, ls="--")
    t = np.linspace(0, 26., 251)
    vc = predict(Plane(), Initial()).critical_v
    for v, color, label, offset in [(-.6, BLUE, "−0.60   crosses", -1),
                                    (vc, MUTED, "−0.50813… critical", 0),
                                    (0., ORANGE, "0.00   returns", 0)]:
        w = Plane(v)
        i = Initial()
        d = samples(evolve(w, i, t[-1]), w, i, t)
        xi = d["x"]-v*t
        a.plot(t, xi, color=color, lw=2.4, ls=":" if v == vc else "-")
        a.annotate(label, (26., xi[-1]), xytext=(7, offset), textcoords="offset points",
                   va="center", fontsize=10, fontweight="bold", color=color)
    a.set(xlim=(0, 38), ylim=(-9, 11), xticks=range(0, 26, 5), yticks=[-8,-4,0,4,8],
          xlabel="Lab time  t", ylabel="Position relative to front  x − vt")
    a.text(28., .52, "Front center", color=MUTED, fontsize=10)
    js = np.linspace(0, .19, 250)
    vs = [predict(Plane(), Initial(j=j)).critical_v for j in js]
    b.plot(js, vs, color=INK, lw=1.8, zorder=3)
    for outcome, col, marker in [("transmit", BLUE, "o"), ("reflect", ORANGE, "x"),
                                 ("unresolved", MUTED, "+")]:
        sub = [r for r in grid if r["observed"] == outcome]
        b.scatter([float(r["j"]) for r in sub], [float(r["v"]) for r in sub],
                  s=18, color=col, marker=marker, linewidths=1)
    b.set(xlim=(-.005, .186), ylim=(-.85, .655), xticks=[0,.03,.06,.09,.12,.15,.18],
          xlabel="Magnitude of compact momentum  |J|", ylabel="Signed front speed  v")
    fig.text(.075, .048, "Negative v means the small-radius side expands to the left.",
             fontsize=10, color=MUTED)
    fig.text(.578, .048, "●   Crosses", color=BLUE, fontweight="bold", fontsize=10)
    fig.text(.699, .048, "×   Returns", color=ORANGE, fontweight="bold", fontsize=10)
    fig.text(.820, .048, "━   Analytic threshold", color=INK, fontsize=10)
    svg = folder / "phase.svg"
    fig.savefig(svg, metadata={"Date": None})
    lines = svg.read_text(encoding="utf-8").splitlines()
    svg.write_text("\n".join(line.rstrip() for line in lines)+"\n", encoding="utf-8")
    if preview:
        fig.savefig(preview, dpi=105)
    plt.close(fig)


if __name__ == "__main__":
    plot(Path("results"))
