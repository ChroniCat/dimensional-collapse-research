"""The exact ordinary vector spectrum and polynomial certificate for the axis."""
import argparse
from pathlib import Path
from experiments.run import write
from solver.axis_stability import vector_mode, vacuum
from validation.axis_stability_proof import certificate


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    rows=[]
    for j in range(6):
        for n in range(4):
            eigen,value,physical=vector_mode(.5,j,n)
            rows.append(dict(j=j,n=n,eigen=eigen,physical=int(physical),at_half=value))
    write(folder,'axis_stability_vector',rows)
    write(folder,'axis_stability_certificate',certificate())
    write(folder,'axis_stability_vacuum',
          [dict(j=j,matter=vacuum(j)[0],radius=vacuum(j)[1]) for j in range(9)])


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,default=Path('results'))
    run(cli.parse_args().output)
