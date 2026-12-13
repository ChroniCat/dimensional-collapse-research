"""Reproduce M2 material tables in axial proper time."""

import argparse
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist

from experiments.run import write
from solver.material import run


def cases():
    for omega in (1.5, 2., 3.):
        for kick in (0., .01):
            for dt in (.025, .0125, .00625):
                yield 4., omega, kick, dt, False, False, 0., 211
            yield 4., omega, kick, .0125, False, True, 0., 211
            for dt in (.0125, .00625):
                yield 1., omega, kick, dt, False, False, 0., 211
        for dt in (.0125, .00625):
            yield 4., omega, 0., dt, True, False, 0., 211
        yield 4., omega, 0., .0125, False, False, .01, 211
    for seed in (212, 213, 214, 215):
        yield 4., 2., .01, .0125, False, False, 0., seed
    yield 4., 1.5, .01, .003125, False, False, 0., 211
    for coordinates in (False, True):
        yield 4., 0., 0., .0015625, coordinates, False, 0., 211


def summarize(settings, net, frames, cracks):
    last = frames[-1]
    ratios = np.array([f["ratio"] for f in frames])
    max_error = max(abs(f["energy_error"]) for f in frames)
    max_work = max(abs(f["work"]) for f in frames)
    scale = max(max_work, frames[0]["kinetic"])
    # Later fragment energy can dwarf the work done during the first break.
    prefix = np.maximum.accumulate([max(abs(f["work"]), frames[0]["kinetic"]) for f in frames])
    prefix_error = max((abs(f["energy_error"])/s for f, s in zip(frames, prefix) if s),
                       default=None)
    result = dict(settings, broken=len(cracks), intact=last["intact"],
                  largest=last["largest"], components=last["components"],
                  first_break_t=cracks[0][0] if cracks else None,
                  t_min=frames[ratios.argmin()]["t"], min_ratio=min(ratios),
                  focus_ratio=ratios[50], focus_axial_scale=frames[50]["axial"]/frames[0]["axial"],
                  end_ratio=ratios[-1], heat=last["heat"], work=last["work"],
                  kinetic0=frames[0]["kinetic"], max_work=max_work, max_error=max_error,
                  rel_error=max_error/scale if scale else None, prefix_error=prefix_error,
                  min_separation=min(pdist(f["q"]).min() for f in frames),
                  max_radius=max(np.linalg.norm(f["q"], axis=1).max() for f in frames),
                  max_speed=max(np.linalg.norm(f["v"], axis=1).max() for f in frames))
    return result


def generate(folder):
    folder.mkdir(parents=True, exist_ok=True)
    summary, history, points, layers = [], [], [], []
    for A, omega, kick, dt, coordinate_rest, unloaded, spin, seed in cases():
        settings = dict(A=A, omega=omega, kick=kick, dt=dt,
                        coordinate_rest=coordinate_rest, unloaded=unloaded, spin=spin, seed=seed)
        net, frames, cracks = run(**settings)
        summary.append(summarize(settings, net, frames, cracks))
        if (A, dt, kick, coordinate_rest, unloaded, spin) != (4., .0125, 0., False, False, 0.):
            continue
        for index, frame in enumerate(frames):
            history.append(dict(A=A, omega=omega, kick=kick, **{
                key: value for key, value in frame.items() if key not in ("q", "v", "live")
            }))
            if index in (0, 35, 40, 50, 100):
                for node, (x, y, z) in enumerate(frame["q"]):
                    points.append(dict(omega=omega, t=frame["t"], node=node,
                                       layer=net.layers[node], x=x, y=y, z=z))
        inner = np.minimum(net.layers[net.i], net.layers[net.j])
        outer = np.maximum(net.layers[net.i], net.layers[net.j])
        for pair in sorted(set(zip(inner[net.bonds], outer[net.bonds]))):
            mask = net.bonds & (inner == pair[0]) & (outer == pair[1])
            layers.append(dict(omega=omega, inner=pair[0], outer=pair[1],
                               original=mask.sum(), broken=(mask & ~frames[-1]["live"]).sum()))
    write(folder, "material_summary", summary)
    write(folder, "material_history", history)
    write(folder, "material_snapshots", points)
    write(folder, "material_layers", layers)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    generate(parser.parse_args().output)
