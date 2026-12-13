"""Check the M2/M4 research tables, including the plotted tracer coordinates."""

import argparse
import csv
from math import isfinite
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from validation.audit import require


def audit(folder):
    def read(name, n):
        with (folder / (name + ".csv")).open(encoding="utf-8") as fp:
            rows = list(csv.DictReader(fp))
        require(len(rows) == n, name + " length")
        return rows

    def small(rows, key, tol):
        errors = [abs(float(r[key])) for r in rows]
        require(all(isfinite(e) and e <= tol for e in errors), key)
        print(f"{key} max {max(errors):.5g}")

    free = read("m2_free", 4)
    require(free[0]["measured"] == "513" and free[0]["n"] == "1024", "free sample")
    for r in free:
        require(r["mismatch"] == r["unresolved"] == "0", "free mismatch")
    small(free, "max_abs_dt", 2e-5)
    require(all(4 < float(r["turn_xi"]) < 10 for r in read("m2_shallow_returns", 3)),
            "finite-screen counterexamples")
    sweep = read("m2_sweep", 43)
    for r in sweep:
        require(sum(int(r[k]) for k in ("deep", "transition", "far")) == int(r["n"]),
                "particle count")
        require(sum(int(r[k+"_deep"]) for k in ("core", "middle", "shell")) == int(r["deep"]),
                "layer count")
        require(float(r["deep_J_used_max"]) <= float(r["deep_J_budget"])+1e-7, "budget")
        if r["profile"] == "aligned":
            require(r["all_deep_excluded"] == "1", "simultaneous entry bound")
    for key in ("K_drift", "work_per_particle", "J_error", "py_error"):
        small(sweep, key, 1e-7)
    for r in sweep:
        if (r["n"], r["seed"]) == ("128", "211") and abs(float(r["g"])) in (0., .02):
            i = (-.02, 0., .02).index(float(r["g"]))
            expected = {"symmetric": [87, 64, 53], "aligned": [50, 0, 43],
                        "cold": [83, 128, 117]}
            require(expected[r["profile"]][i] == int(r["deep"]), "refinement")
    small(read("m2_switch", 12), "balance_per_particle", 1e-7)
    small(read("m2_flat", 9), "K_drift", 1e-7)
    require(all(0 <= int(r["deep"]) <= 128 for r in read("m2_history", 333)), "history")
    pts = read("m2_snapshots", 384)
    for g, count in zip((-.02, 0., .02), (87, 64, 53)):
        require(sum(float(r["xi"]) >= 4 for r in pts if float(r["g"]) == g) == count,
                "snapshot count")

    null = read("m4_null", 18)
    small(null, "abs_diff", 1e-10)
    for r in null:
        require(-float(r["ricci_integral"]) + 1e-8 >= float(r["cost_lower_bound"]), "cost")
    require([r["observed"] for r in read("m4_motion", 4) if float(r["j"]) == .1]
            == ["transmit", "reflect"], "barrier")
    small(read("melvin_field", 8), "max_relative_residual", 1e-8)
    turns = read("melvin_turns", 20)
    require(all(r["prediction"] == r["observed"] for r in turns), "Melvin threshold")
    small(turns, "rho_rel_error", 1e-8)
    for k in ("wave_residual", "gamma_integral_error", "gamma_t_error", "gamma_x_error"):
        small(read("pulse_field", 6), k, 1e-9)
    small(read("pulse_probes", 12), "max_work_residual", 1e-9)
    small(read("pulse_min", 12), "abs_error", 1e-9)
    require(all(float(r["last_t"]) >= 0 for r in read("pulse_duration", 18) if r["last_t"]),
            "duration")
    shape = read("pulse_cloud", 201)
    frames = read("pulse_cloud_points", 1536)
    for idx in (0, 100, 200):
        r = shape[idx]
        frame = [q for q in frames if q["t"] == r["t"]]
        require(sorted(int(p["id"]) for p in frame) == list(range(512)), "frame ids")
        x, y, z = [np.array([float(q[k]) for q in frame])
                   for k in ("transverse", "transverse_y", "arc")]
        ratio = np.sqrt(2*np.sum(z*z)/np.sum(x*x+y*y))
        require(abs(ratio-float(r["ratio"])) < 1e-10, "frame ratio")
    res = read("pulse_cloud_resolution", 20)
    require(all(.0042 < float(r["ratio"]) < .0043 for r in res if float(r["t"]) == 0),
            "resolution")
    require(ET.parse(folder / "cloud.svg").getroot().tag.endswith("svg"), "plot")
    print("M2/M4 checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, default=Path("results"), nargs="?")
    audit(parser.parse_args().folder)
