"""Audit the 16 M2/M3/M4 round-three tables without calling the generators."""

import argparse
import csv
from itertools import product
from math import (asinh, cos, cosh, exp, expm1, fsum, hypot, isclose, isfinite,
                  log, pi, sin, sinh, sqrt)
from pathlib import Path

from scipy.integrate import quad

from validation.audit import require


def read(folder, name, count, fields):
    """Enforce the schema, including missing columns, extra cells and NaNs."""
    schema = fields.split()
    keys = [s.rstrip("?") for s in schema]
    optional = {s[:-1] for s in schema if s.endswith("?")}
    rows = []
    with (folder / (name+".csv")).open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames == keys, name+" header")
        for line, row in enumerate(reader, 2):
            where = f"{name} line {line}"
            require(None not in row and None not in row.values(), where+" width")
            for key, value in row.items():
                if value == "" and key in optional:
                    row[key] = None
                elif key in ("profile", "schedule", "case", "predicted", "observed"):
                    require(value, where+" missing "+key)
                elif key in ("coordinate_rest", "unloaded", "overlap"):
                    require(value in ("True", "False"), where+" invalid "+key)
                    row[key] = value == "True"
                else:
                    require(value and isfinite(float(value)), where+" invalid "+key)
                    row[key] = float(value)
            rows.append(row)
    require(len(rows) == count, name+" length")
    return rows


def index(rows, fields, expected=None):
    table = {tuple(r[k] for k in fields.split()): r for r in rows}
    require(len(table) == len(rows), "duplicate "+fields)
    if expected is not None:
        require(set(table) == set(expected), "wrong grid "+fields)
    return table


def close(actual, expected, label, *, rel=2e-10, tol=1e-12):
    require(actual is not None and isclose(actual, expected, rel_tol=rel, abs_tol=tol),
            f"{label} got {actual}, expected {expected}")


def warm(folder):
    cols = "t ratio plane arc lifted_arc turns full_turn phase rank mean_E inside"
    rows = read(folder, "warm_scan", 55,
                "seeds swirl spread step "+cols+" L_drift work_residual")
    history = read(folder, "warm_history", 201, cols)
    reference = (512, .01, .001, .04)
    specs = [(512, v, j, .04) for v, j in ((0, 0), (0, .001), (.01, 0),
             (.01, 1e-5), (.01, 1e-4), (.01, .001), (.01, .01))]
    specs += [(n, .01, .001, .04) for n in (128, 256, 1024)] + [(512, .01, .001, .02)]
    times = (-5, -.5, 0, .5, 5)
    tab = index(rows, "seeds swirl spread step t", (s+(t,) for s in specs for t in times))
    for i, r in enumerate(history):
        close(r["t"], (i-100)/20, "warm clock")
    for r in rows+history:
        close(r["ratio"], r["arc"]/r["plane"], "warm thickness")
        require(r["plane"] > 0 and 0 < r["arc"] <= r["lifted_arc"]+1e-11 and
                r["mean_E"] >= 1 and r["turns"] >= 0, "warm sizes")
        for k in ("full_turn", "phase", "rank", "inside"):
            require(0 <= r[k] <= 1, "warm "+k)
        for k in ("full_turn", "inside"):
            n = 2*r.get("seeds", 512)*r[k]
            close(n, round(n), "warm particle count")
    for r in rows:
        require(0 <= r["L_drift"] < 1e-9 and 0 <= r["work_residual"] < 1e-9, "warm drift")
        if not r["spread"] or r["t"] == -5:
            require(r["phase"] == 1 and r["turns"] == r["full_turn"] == 0, "warm rest")
    for t in times:
        for step in (.04, .02):
            row = tab[reference[:3]+(step, t)]
            for k in cols.split():
                close(row[k], history[int(100+20*t)][k], "warm refinement "+k, tol=2e-8)
    require(.0042 < tab[512, 0, 0, .04, 0]["ratio"] < .0043, "cold cloud")
    for n in (128, 256, 512, 1024):
        r = tab[n, .01, .001, .04, 0]
        require(.0183 < r["ratio"] < .0186 and .83 < r["full_turn"] < .84 and
                .50 < r["rank"] < .53 and r["inside"] == 1, "warm focus")
    print("Warm cloud focus ratio", history[100]["ratio"])


def material(folder):
    settings = "A omega kick dt coordinate_rest unloaded spin seed"
    runs = read(folder, "material_summary", 52, settings+
                " broken intact largest components first_break_t? t_min min_ratio focus_ratio"
                " focus_axial_scale end_ratio heat work kinetic0 max_work max_error rel_error?"
                " prefix_error? min_separation max_radius max_speed")
    summary = index(runs, settings)
    omegas = (1.5, 2, 3)
    expected = set()
    for w in omegas:
        for kick in (0, .01):
            for A, dt in ((4, .025), (4, .0125), (4, .00625), (1, .0125), (1, .00625)):
                expected.add((A, w, kick, dt, False, False, 0, 211))
            expected.add((4, w, kick, .0125, False, True, 0, 211))
        expected.add((4, w, 0, .0125, False, False, .01, 211))
        for dt in (.0125, .00625):
            expected.add((4, w, 0, dt, True, False, 0, 211))
    expected.update((4, 2, .01, .0125, False, False, 0, seed) for seed in range(212, 216))
    expected.add((4, 1.5, .01, .003125, False, False, 0, 211))
    expected.update((4, 0, 0, .0015625, rest, False, 0, 211) for rest in (True, False))
    require(set(summary) == expected, "material sweep")
    for r in runs:
        broken = r["broken"]
        require(broken in range(217) and r["components"] in range(1, 56) and
                (r["first_break_t"] is None) == (broken == 0), "material fracture")
        close(r["intact"], 1-broken/216 if r["omega"] else 0, "remaining bonds")
        require(0 < r["largest"] <= 1 and r["min_separation"] > 0 and
                0 < r["min_ratio"] <= min(r["focus_ratio"], r["end_ratio"])+1e-10,
                "material sizes")
        if r["unloaded"]:
            require(broken == r["max_work"] == r["work"] == 0, "unloaded control")
        scale = max(r["max_work"], r["kinetic0"])
        if scale:
            close(r["rel_error"], r["max_error"]/scale, "work normalization")
            require(0 <= r["rel_error"] <= r["prefix_error"]+1e-12 < .0041, "work balance")
        else:
            require(r["rel_error"] is r["prefix_error"] is None and r["max_error"] < 1e-18,
                    "zero work")
    hist = read(folder, "material_history", 303,
                "A omega kick t tau ratio plane axial intact largest components heat work"
                " energy_error kinetic elastic")
    times = [i/10 for i in range(-50, 51)]
    frames = (-5, -1.5, -1, 0, 5)
    h = index(hist, "omega t", product(omegas, times))
    points = read(folder, "material_snapshots", 825, "omega t node layer x y z")
    p = index(points, "omega t node", product(omegas, frames, range(55)))
    layer_rows = read(folder, "material_layers", 15, "omega inner outer original broken")
    bonds = {(0, 0): 36, (0, 1): 24, (0, 2): 60, (1, 2): 24, (2, 2): 72}
    layers = index(layer_rows, "omega inner outer", ((w, *b) for w in omegas for b in bonds))
    for w, lost, largest in zip(omegas, (164, 44, 0), (17, 47, 55)):
        series = [h[w, t] for t in times]
        out = summary[4, w, 0, .0125, False, False, 0, 211]
        fine = summary[4, w, 0, .00625, False, False, 0, 211]
        require(out["broken"] == fine["broken"] == lost and
                fine["max_error"] < .4*out["max_error"], "material refinement")
        close(out["largest"], largest/55, "largest component")
        for k in ("intact", "largest", "components", "heat", "work"):
            close(series[-1][k], out[k], "final "+k)
        close(out["min_ratio"], min(r["ratio"] for r in series), "minimum ratio")
        close(out["focus_ratio"], h[w, 0]["ratio"], "focus ratio")
        close(out["end_ratio"], series[-1]["ratio"], "final ratio")
        close(out["max_error"], max(abs(r["energy_error"]) for r in series), "peak error")
        close(series[-1]["tau"], 72.35019759, "proper time", tol=1e-6)
        for before, now in zip(series, series[1:]):
            require(before["tau"] < now["tau"] and before["intact"] >= now["intact"]
                    and before["heat"] <= now["heat"], "material irreversibility")
        for r in series:
            require(r["A"] == 4 and r["kick"] == 0 and r["components"] in range(1, 56),
                    "material history")
            close(r["ratio"], r["axial"]/r["plane"], "material ratio")
            close(r["kinetic"]+r["elastic"]+r["heat"], r["work"]+r["energy_error"],
                  "material energy", tol=1e-10)
        heat, fractures = 0., 0
        for (i, j), count in bonds.items():
            row = layers[w, i, j]
            require(row["original"] == count and row["broken"] in range(count+1), "bond census")
            strength = (1.5, 1., .7)
            cap = 2*w*w*sqrt(strength[i]*strength[j])*((.24, .19, .14)[j]/pi)**2
            heat += row["broken"]*cap
            fractures += row["broken"]
        require(fractures == lost, "layer fractures")
        close(heat, out["heat"], "fracture heat")
        for t in frames:
            pts = [p[w, t, i] for i in range(55)]
            for i, point in enumerate(pts):
                require(point["layer"] == p[1.5, -5, i]["layer"] in (0, 1, 2), "layer tag")
            plane = sqrt(fsum(q["x"]**2+q["y"]**2 for q in pts)/110)
            axial = sqrt(fsum(q["z"]**2 for q in pts)/55)
            close(plane, h[w, t]["plane"], "snapshot plane")
            close(axial, h[w, t]["axial"], "snapshot axial")
    require(.971 < summary[4, 3, 0, .0125, False, False, 0, 211]["min_ratio"] < .972,
            "stiff material")
    print("Material broken links", [summary[4, w, 0, .0125, False, False, 0, 211]["broken"]
                                    for w in omegas])


def ramp(A, T, n):
    a, b = pi*T*hypot(n, 1), pi*T*hypot(n, exp(-A))
    return sinh((a-b)/2)**2/(sinh(a)*sinh(b))


def area_integral(r, T):
    # Integrate directly in x=2*pi*T*(Omega_out - minimum Omega_out).
    # Split at the narrow low-momentum boundary. At T>=1, n>8 and x>50
    # contribute below 1e-15 relative to the leading term on this grid.
    rate = 2*pi*T
    def level(n):
        start = hypot(n, r)
        def integrand(x):
            w = start+x/rate
            v = sqrt(1+n*n+x*(w+start)/(rate*r*r))
            return w*w*exp(-x)*expm1(-rate*(v-w)/2)**2/(
                expm1(-rate*w)*expm1(-rate*v))
        edge = min(25., 100*rate*r*r)
        val = quad(integrand, 0, 50, points=[edge], epsabs=1e-11, epsrel=1e-11)[0]
        return val*exp(-rate*start)/rate
    return fsum(level(n) for n in range(1, 9))/(pi*r**3)


def kk(folder):
    rows = read(folder, "kk_modes", 35,
                "profile A T M n peak_gap out_gap occupation beta_abs wronskian_error"
                " exact_occupation? tail_squeeze_bound S lower_tail_only upper_tail_only")
    profiles = ("pulse", "ramp", "axis")
    modes = index(rows, "profile T n", ((p, T, n) for p in profiles
                  for T in ((1,) if p == "axis" else (.25, 1, 4)) for n in range(5)))
    for (p, T, n), r in modes.items():
        require(r["M"] == 1 and r["A"] == 4 and r["S"] == (96 if p == "axis" else 18)
                and 0 <= r["wronskian_error"] < 1e-8, "mode settings and invariant")
        close(r["peak_gap"], hypot(n*exp(4), 1), "peak gap")
        close(r["out_gap"], r["peak_gap"] if p == "ramp" else hypot(n, 1), "out gap")
        beta, bound = r["beta_abs"], r["tail_squeeze_bound"]
        require(beta >= 0 and bound >= 0, "mode sign")
        close(r["occupation"], beta**2, "occupation", tol=0.)
        for side, sign in (("lower", -1), ("upper", 1)):
            close(r[side+"_tail_only"], sinh(max(0., asinh(beta)+sign*bound))**2,
                  "occupation interval", tol=1e-19)
        if p == "axis":
            require(r["exact_occupation"] is None, "axis exact column")
            continue
        V = T*T*(1-exp(-8))
        c = cos(pi*sqrt(.25-V)) if V <= .25 else cosh(pi*sqrt(V-.25))
        exact = ramp(4, T, n) if p == "ramp" else (c/sinh(pi*T*hypot(n, 1)))**2
        close(r["exact_occupation"], exact, "analytic occupation", tol=0.)
        close(beta, sqrt(exact), "mode integration", tol=1e-9)
    axis = modes["axis", 1, 1]
    require(7e-7 < axis["lower_tail_only"] < axis["upper_tail_only"] < 2e-6, "axis tails")
    checks = read(folder, "kk_checks", 54,
                  "profile A T M n S rtol beta_abs wronskian_error canonical_beta_abs"
                  " canonical_wronskian_error formulation_diff exact_beta_abs?"
                  " tail_squeeze_bound squeeze_diff?")
    tolerances = (1e-6, 1e-9, 1e-12)
    index(checks, "profile n S rtol", ((p, n, s, tol) for p in profiles for n in (0, 1)
          for s in ((24, 48, 96) if p == "axis" else (8, 12, 18)) for tol in tolerances))
    for r in checks:
        m = modes[r["profile"], 1, r["n"]]
        tol, beta = r["rtol"], r["beta_abs"]
        require(r["A"] == 4 and r["M"] == r["T"] == 1 and
                0 <= r["wronskian_error"] < 20*tol and
                0 <= r["canonical_wronskian_error"] < 1e-9 and
                0 <= r["formulation_diff"] < 20*tol+1e-10, "mode convergence")
        close(r["formulation_diff"], abs(beta-r["canonical_beta_abs"]), "ODE difference", tol=5e-12)
        if r["S"] == m["S"]:
            close(m["beta_abs"], r["canonical_beta_abs"], "mode cross-check", tol=1e-8)
            close(m["tail_squeeze_bound"], r["tail_squeeze_bound"], "tail", tol=0.)
        if m["exact_occupation"] is None:
            require(r["exact_beta_abs"] is r["squeeze_diff"] is None, "axis blank")
        else:
            close(r["exact_beta_abs"], sqrt(m["exact_occupation"]), "exact beta")
            diff = abs(asinh(beta)-asinh(r["exact_beta_abs"]))
            close(r["squeeze_diff"], diff, "squeeze", tol=5e-12)
            require(diff <= r["tail_squeeze_bound"]+20*tol+1e-10, "truncation bound")
    depths = (1, 2, 4, 6, 8, 10, 12, 16, 20)
    labels = ("fixed", "slow", "threshold")
    tower = read(folder, "kk_tower", 18,
                 "schedule A T M r cutoff zero_occupation first_occupation kk_occupation"
                 " kk_energy scaled_energy energy_tail_bound")
    density = read(folder, "kk_density", 27,
                   "schedule A T mass r area_energy_lower area_energy_upper scaled_lower scaled_upper")
    tab = index(tower, "schedule A", product(labels[:2], depths))
    areas = index(density, "schedule A", product(labels, depths))
    for (label, A), d in areas.items():
        T, r = 1+(0, 2, 3)[labels.index(label)]*A/(2*pi), exp(-A)
        close(d["T"], T, "area schedule")
        close(d["r"], r, "area radius", tol=0.)
        lo, hi = d["area_energy_lower"], d["area_energy_upper"]
        val = area_integral(r, T)
        require(d["mass"] == 1 and 0 < lo <= hi < 2*lo and
                lo*(1-1e-8) <= val <= hi*(1+1e-8), "area quadrature")
        for key in ("lower", "upper"):
            close(d["scaled_"+key], d["area_energy_"+key]*r**3, "area scaling", tol=0.)
        if label == "threshold":
            continue
        t = tab[label, A]
        require(t["M"] == 1 and t["T"] == d["T"] and t["r"] == d["r"]
                and t["cutoff"] == 12, "tower parameters")
        occ = [ramp(A, T, n) for n in range(13)]
        E = 2*fsum(hypot(n, r)*occ[n] for n in range(1, 13))
        for k, ref in zip(("zero_occupation", "first_occupation", "kk_occupation",
                           "scaled_energy", "kk_energy"), (occ[0], occ[1], 2*sum(occ[1:]), E, E/r)):
            close(t[k], ref, "tower "+k, tol=0.)
        require(2*hypot(13, r)*ramp(A, T, 13)/r <= t["energy_tail_bound"] < E/r*1e-20,
                "tower tail")
    require(tab["slow", 4]["kk_energy"] > tab["slow", 12]["kk_energy"] and
            areas["slow", 4]["area_energy_upper"] < areas["slow", 12]["area_energy_lower"],
            "fixed momentum vs area")
    print("KK area energy, slow A=12", areas["slow", 12]["area_energy_lower"])


def bubble(folder):
    rings = read(folder, "bubble_ring", 17,
                 "case sigma L kappa delta h lam Rcrit? R0 mu acc0 predicted observed tau_end"
                 " R_end min_beta_plus min_beta_minus angular_err sign_err R2_err")
    wells = read(folder, "bubble_wells", 7,
                 "a radius_ratio B delta kappa sigma0 width tilt q L_endpoint L_NEC z_NEC"
                 " L_growth_upper? overlap L_used c_theta_sq_top width_over_inner_AdS"
                 " width_times_s Rcrit_est? width_over_Rcrit?")
    for w, a in zip(wells, (1e-5, 2e-5, .001, .01, .1, log(2), log(20))):
        close(w["a"], a, "well excursion")
        require(w["B"] == 1024 and w["kappa"] == w["delta"] == 1, "well inputs")
        close(w["radius_ratio"], exp(-a), "well radius")
        close(w["sigma0"], a*32/3, "tension")
        close(w["width"], a*log(9)/16, "width")
        close(w["q"], w["sigma0"]**2, "tension ratio")
        close(w["L_endpoint"], 1/expm1(2*a), "endpoint")
        z = w["z_NEC"]
        peak = z**2*(1024*(1-z)**2-3+2*z)-z*(1-z)*(1024*(1-2*z)-3)/a
        close(w["L_NEC"], peak, "NEC maximum")
        close(w["L_used"], 1.05*peak, "offset")
        require(0 < z < 1 and peak > w["L_endpoint"] and w["c_theta_sq_top"] < -3 and
                w["overlap"] == (a <= 2e-5), "well diagnostic")
        if w["q"] < 1:
            close(w["L_growth_upper"], (1-w["q"])**2/(4*w["q"]), "growth bound")
        else:
            require(w["L_growth_upper"] is None, "no growth bound")
        if w["overlap"]:
            close(w["width_over_Rcrit"], w["width"]/w["Rcrit_est"], "thin wall ratio")
        else:
            require(w["Rcrit_est"] is w["width_over_Rcrit"] is None, "no critical estimate")
    require([r["case"] for r in rings] == (["threshold"]*5+["zero_mass"])*2+
            ["equal_bound", "large_offset", "negative_h", "weak_gravity", "small_step_estimate"],
            "ring cases")
    for key, ref in (("sigma", "sigma0"), ("L", "L_used"), ("Rcrit", "Rcrit_est")):
        close(rings[-1][key], wells[0][ref], "small step "+key)
    for i, r in enumerate(rings):
        R, k, s = r["R0"], r["kappa"], r["kappa"]*r["sigma"]
        h, c = (1/r["sigma"]-s)/2, k*r["L"]
        close(r["h"], h, "junction h")
        close(r["lam"], h*h-c, "junction lambda")
        if h > sqrt(c):
            root = sqrt(h*h-c)
            close(r["Rcrit"], 1/sqrt(2*root*(h+s+root)), "critical radius")
        else:
            require(r["Rcrit"] is None, "wrong branch")
        if r["case"] == "threshold":
            close(R/r["Rcrit"], (.7, .999, 1, 1.001, 1.4)[i % 6], "threshold sample")
        if r["case"] == "zero_mass":
            close(r["mu"], 0, "zero mass")
            close(r["tau_end"], R*log(2+sqrt(3)), "doubling time", rel=2e-8)
        minus = sqrt(1+(c+k)*R*R)
        plus = sqrt(1-r["mu"]+c*R*R)
        close(minus-plus, s*R, "angular junction")
        close((r["acc0"]+(c+k)*R)/minus-(r["acc0"]+c*R)/plus, s,
              "temporal junction", tol=1e-8)
        state = "static" if abs(r["acc0"]) < 1e-10 else "grow" if r["acc0"] > 0 else "shrink"
        require(r["predicted"] == r["observed"] == state and 0 <= r["mu"] < 1 and
                min(r["min_beta_plus"], r["min_beta_minus"]) > 0, "ring sign")
        close(r["R_end"]/R, {"grow": 2, "shrink": .5, "static": 1}[state], "stop event")
        for key in ("angular_err", "sign_err", "R2_err"):
            require(0 <= r[key] < 1e-8, key)
    print("Ring trajectories", len(rings), "overlaps", sum(w["overlap"] for w in wells))


def thick(folder):
    outer = read(folder, "thick_exterior", 182,
                 "z b u radius F V nec_minus azimuth_0 azimuth_3")
    inner = read(folder, "thick_interior", 65, "v t3 a u radius V u_t nec_minus")
    cols = "initial p b radius tau proper gamma radial azimuthal compact volume energy_error"
    paths = read(folder, "thick_fall", 303, cols)
    events = read(folder, "thick_focus", 3, cols)
    for r in outer+inner:
        close(r["radius"], exp(r["u"]), "circle radius")
        require(r["V"] < 0 and 0 < r["nec_minus"] <= -2*r["V"]+1e-7, "NEC")
    for a, b in zip(outer, outer[1:]):
        require(a["z"] < b["z"] and a["u"] > b["u"], "exterior monotonicity")
    for r in outer:
        z = r["z"]
        close(z*hypot(1, r["b"]), 1, "exterior b")
        close(r["F"], 1+100*z*(z/(.0001+z))**7, "exterior F")
        close(r["azimuth_0"], r["b"]/r["radius"], "azimuth")
        close(r["azimuth_3"], r["azimuth_0"]*cosh(3), "slice growth")
    for k in ("u", "radius", "V", "nec_minus"):
        close(outer[-1][k], inner[0][k], "cone matching "+k)
    require(.043 < outer[-1]["radius"] < .044 and .039 < inner[-1]["radius"] < .04 and
            inner[32]["u_t"] < -.5 and .311 < inner[-1]["t3"] < .312, "interior range")
    for i, r in enumerate(inner):
        close(r["v"], pi*i/64, "interior grid")
        close(r["a"], inner[32]["a"]*sin(r["v"]), "interior scale")
        close(r["u"]+inner[-1-i]["u"], 2*inner[32]["u"], "interior symmetry")
        require(r["u_t"] <= 0 and (not i or r["t3"] > inner[i-1]["t3"]), "interior clock")
    target, = [r for r in outer if abs(r["radius"]-.05) < 1e-11]
    foci = index(events, "initial", ((a,) for a in (.5, .9, .99)))
    for (initial,), focus in foci.items():
        seq = [r for r in paths if r["initial"] == initial]
        require(len(seq) == 101 and seq[0]["p"] == 0, "trajectory grid")
        close(seq[0]["radius"], initial, "launch radius")
        close(seq[-1]["b"], target["b"], "arrival level")
        close(seq[-1]["radius"], .05, "arrival radius")
        E = seq[0]["b"]/initial
        for r in seq+[focus]:
            require(0 <= r["energy_error"] < 1e-9 and r["b"] > 0, "fall energy")
            close(r["gamma"], cosh(r["p"]), "boost")
            close(r["b"]*r["gamma"]/r["radius"], E, "conserved energy")
            close(r["azimuthal"], cosh(r["tau"])/r["gamma"], "azimuthal separation")
            close(r["compact"], r["radius"]/initial, "compact separation")
            close(r["volume"], r["radial"]*r["azimuthal"]*r["compact"], "volume")
        pairs = list(zip(seq, seq[1:]))
        require(all(b["proper"] > a["proper"] and b["radius"] < a["radius"]
                    and b["p"] > a["p"] for a, b in pairs), "infall order")
        (before, after), = [(a, b) for a, b in pairs if a["radial"] > 0 >= b["radial"]]
        close(focus["radial"], 0, "caustic", tol=1e-8)
        for key in ("p", "proper", "radius", "tau"):
            require((before[key]-focus[key])*(after[key]-focus[key]) < 0, "focus "+key)
    print("Thick wall cone radius", outer[-1]["radius"], "foci", len(foci))


def audit(folder):
    for check in (warm, material, kk, bubble, thick):
        check(Path(folder))
    print("Round 3 checks passed for 16 CSV tables")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, default=Path("results"), nargs="?")
    audit(parser.parse_args().folder)
