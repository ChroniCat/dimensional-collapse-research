"""Check all eight fall/material CSVs from their contents alone."""
import argparse
import csv
from collections import Counter
from math import isclose, isfinite, sqrt, cosh, pi
from pathlib import Path

import numpy as np

from validation.audit import require


def rows(folder, name, count, optional=()):
    with (Path(folder)/("falling_"+name+".csv")).open(encoding="utf-8") as stream:
        source = csv.DictReader(stream)
        out = list(source)
        require(len(out) == count and len(source.fieldnames) == len(set(source.fieldnames)), name)
    for r in out:
        require(None not in r and None not in r.values(), name+" shape")
        for k, v in r.items():
            if k in ("control", "stage", "background"):
                continue
            if not v and k in optional:
                r[k] = None
            else:
                r[k] = float(v)
                require(isfinite(r[k]), name+" "+k)
    return out


def close(a, b, tol=1e-9):
    require(isclose(a, b, rel_tol=tol, abs_tol=tol), f"{a} unequal to {b}")


def components(edges):
    groups = [{i} for i in range(55)]
    for i, j in edges:
        a = next(g for g in groups if i in g)
        b = next(g for g in groups if j in g)
        if a != b:
            a.update(b)
            groups.remove(b)
    return groups


def audit(folder):
    tides = rows(folder, "tides", 104)
    summary = rows(folder, "summary", 44, ("first_break", "rel_error", "free_error"))
    for bg, prefix in (("thick", ""), ("normal", "normal_")):
        ref = [r for r in tides if r["background"] == bg]
        require(len(ref) == 52, "tidal samples")
        close(ref[0]["radius"], .9)
        close(ref[-1]["radius"], .05)
        for a, b in zip(ref, ref[1:]):
            require(a["proper"] < b["proper"] and a["p"] < b["p"] and
                    a["radius"] > b["radius"], "trajectory order")
        for r in ref:
            close(cosh(r["p"]), r["gamma"])
            close(sum(r[k] for k in ("kx", "ky", "kz")), r["ricci_trace"])
            require(0 <= r["trace_error"] < 2e-8 and 0 <= r["tensor_error"] < 2e-8, "trace")
            require(r["gradient_max"] > 0 and r["curvature_max"] > 0, "curvature")
        runs = [r for r in summary if r["background"] == bg]
        require(Counter(r["control"] for r in runs) ==
                Counter(main=12, sweep=4, contact=1, unloaded=1, kick=2, rotate=2), "controls")
        for r in runs:
            if r["omega"]:
                require(r["min_dist"] > .18 and r["min_principal"] > .19, "material collapse")
            else:
                require(0 < r["free_error"] < 5.e-7, "free benchmark")
            require(0 <= r["local_step"] < .27 and r["max_speed"] < 60 and
                    r["max_radius"] < 3.5, "local scales")
            if r["control"] != "unloaded":
                close(r["rel_error"], r["peak_error"]/r["peak_work"])
                require(r["rel_error"] < .00004, "work")
        history = rows(folder, prefix+"history", 208)
        points = rows(folder, prefix+"snapshots", 660)
        bond = rows(folder, prefix+"bonds", 216, ("break_1", "break_2", "break_20"))
        bonds = {(int(r["i"]), int(r["j"])): r for r in bond}
        for w in (0, 1, 2, 20):
            group = [r for r in runs if r["omega"] == w and r["control"] == "main"]
            require(sorted(r["step"] for r in group) == [.00025, .0005, .001], "step grid")
            run, = [r for r in group if r["step"] == .0005]
            require(all(r["broken"] == run["broken"] for r in group), "refinement")
            seq = [r for r in history if r["omega"] == w]
            require(len(seq) == 52, "history count")
            idx = min(range(52), key=lambda i: abs(seq[i]["proper"]-
                      (1.818074303953 if bg == "thick" else 1.805364254199)))
            close(seq[idx]["proper"], 1.818074303953 if bg == "thick" else 1.805364254199)
            for stage, frame in (("start", seq[0]), ("focus", seq[idx]), ("end", seq[-1])):
                pts = [r for r in points if r["omega"] == w and r["stage"] == stage]
                require([r["node"] for r in pts] == list(range(55)), "node identifiers")
                q = np.array([[r[k] for k in "xyz"] for r in pts])
                if stage == "start":
                    start = q
                    norm = (q*q).sum(axis=0)
                    layers = np.digitize(np.linalg.norm(q, axis=1)*sqrt(2)/3, [.52, .78])
                    i, j = np.triu_indices(55, 1)
                    near = np.linalg.norm(q[i]-q[j], axis=1) < 1.001
                    require(set(zip(i[near], j[near])) == set(bonds) and len(bonds) == 216,
                            "nearest-neighbour graph")
                np.testing.assert_array_equal(layers, [r["layer"] for r in pts])
                close(np.min(np.linalg.norm(q[i]-q[j], axis=1)), frame["min_dist"])
                close(np.dot(q[:, 0], start[:, 0])/norm[0], frame["order_x"])
                for a, k, x in zip("xyz", ("radial", "azimuthal", "compact"),
                                   np.sqrt((q*q).sum(axis=0)/norm)):
                    close(x, frame[k])
                    if stage != "start":
                        close(x, run[stage+"_"+a])
            times = {e: rec["break_"+str(w)] for e, rec in bonds.items()} if w else {}
            failed = {e for e, t in times.items() if t is not None}
            require(len(failed) == run["broken"] and seq[idx]["broken"] == run["broken_focus"],
                    "broken links")
            if failed:
                close(min(times[e] for e in failed), run["first_break"])
                require(all(0 < times[e] <= seq[-1]["proper"] for e in failed), "break clock")
            else:
                require(run["first_break"] is None, "no first break")
            if w == 2:
                require(failed == {e for e in bonds if start[e[0], 1] != start[e[1], 1]},
                        "fractures between azimuthal planes")
                require(sorted(len(g) for g in components(set(bonds)-failed)) == [9, 9, 12, 12, 13],
                        "plane sizes")
            k = np.array([1.5, 1., .7])[layers]
            lim = np.array([.24, .19, .14])[layers]
            cost = {(i, j): 2*w*w*sqrt(k[i]*k[j])*(min(lim[i], lim[j])/pi)**2 for i, j in failed}
            for row, geo in zip(seq, ref):
                for key in ("proper", "p", "radius"):
                    close(row[key], geo[key])
                gone = {e for e in failed if times[e] <= row["proper"]}
                groups = components(set(times)-gone)
                close(row["broken"], len(gone))
                close(row["components"], len(groups))
                close(row["largest"], max(map(len, groups))/55)
                close(row["heat"], sum(cost[e] for e in gone))
                close(row["kinetic"]+row["elastic"]+row["heat"]-row["work"],
                      row["energy_error"], 2e-7)
            close(seq[-1]["largest"], run["largest"])
            close(seq[-1]["components"], run["components"])
        print(bg, "falling material checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("results"))
    audit(parser.parse_args().folder)
