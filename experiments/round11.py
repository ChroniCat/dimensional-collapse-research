"""Reproduce the complete round-eleven core data and scientific figure."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from experiments.lightcone_constraints import run as lightcone
from experiments.quench_state_transfer import run as transfer
from experiments.local_dimension_probe import run as local_probe
from experiments.null_waveguide import generate as waveguide
from experiments.ramond_multiplet_gap import run as ramond
from experiments.round11_figure import run as figure


def run(output='results',jobs=4):
    output=Path(output)
    output.mkdir(parents=True,exist_ok=True)
    tasks=(lightcone,transfer,local_probe,waveguide,ramond)
    if jobs<=1:
        for task in tasks:
            task(output)
    else:
        with ProcessPoolExecutor(max_workers=min(jobs,len(tasks))) as pool:
            futures=[pool.submit(task,output) for task in tasks]
            for future in futures:
                future.result()
    figure(output)
    print('Round 11 reproduction complete:',output)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='results')
    parser.add_argument('--jobs',type=int,default=4)
    args=parser.parse_args()
    run(args.output,args.jobs)
