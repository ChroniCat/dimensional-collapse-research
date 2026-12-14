"""Generate minimal-mode weights and conformal-stress tables on the regular axis."""
import argparse
from pathlib import Path
from math import pi,sqrt

from experiments.run import write
from solver.axis_quantum import (axis_weights, stress, product_constants,
                                product_green, falling_stress)


def run(folder):
    folder = Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    write(folder,'axis_quantum_modes', (axis_weights(n,m) for m in (0.,1.) for n in range(6)))
    radii = (0.,1e-6,1e-4,.001,.01,.02,.05,.1,.2,.3,.5,.7,.9,.99,.9999,1.)
    write(folder,'axis_quantum_stress', (stress(r,mu) for mu in (.5,1.,2.) for r in radii))
    write(folder,'axis_quantum_constants', (product_constants(split=s) for s in (.0025,.005,.01,.02)))
    write(folder,'axis_quantum_green', (
        dict(cutoff=t,r=r,product_green=product_green(t,1.,1-2*r*r),
             original_green=sqrt(1-r*r)*product_green(t,1.,1-2*r*r))
        for t in (.2,.1,.05,.025,.0125) for r in (0.,.2,.6)))
    write(folder,'axis_quantum_fall',(falling_stress(i*pi/60) for i in range(61)))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('results'))
    run(parser.parse_args().output)
