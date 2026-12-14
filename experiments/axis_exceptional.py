"""Exceptional-harmonic Lie orbits, boundary obstruction and static response."""
import argparse
from math import asinh,exp,sqrt,tanh
from pathlib import Path
from scipy.integrate import quad
from experiments.run import write
from solver.axis_exceptional import (constant_shoot,embedding,killing,lie_amplitudes,
                                    slow_domain,slow_trace,static_response,
                                    trace_growth,trace_regular)


def run(folder):
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    write(folder,'axis_exceptional_embedding',
          [dict(rho=rho,**embedding(rho),killing=killing(rho))
           for rho in (0.,.1,.25,.5,1.,2.,4.,6.,8.)])
    rows=[]
    b,nu=2+sqrt(2),sqrt(2)
    for X in range(1,9):
        R=exp(X);rho=asinh(R)
        x,h=R*R/(1+R*R),1/(1+R*R)
        f=R/(1+R*R)**(b/2)
        a,c,J,p,v,D=lie_amplitudes(X,True)
        domain=slow_domain(X)
        integral=quad(lambda z:slow_domain(z)['form_density'],0,X,
                      epsabs=1e-10,epsrel=2e-11)[0]
        moment=quad(lambda r:trace_regular(r,1)*slow_trace(r)*tanh(r),0,rho,
                    epsabs=1e-11,epsrel=2e-11)[0]
        rows.append(dict(X=X,rho=rho,f=f,radial_vector=-(1-b*x)*f/(h*sqrt(x)),
                         angular_vector=D,alpha=(a-c)/2,J=J,field=v,D=D,
                         trace=b*b*f,**domain,form_integral=integral,
                         form_scaled=integral*exp(-(4-2*nu)*X),
                         moment=moment,moment_exact=2*nu*trace_growth(1)))
    write(folder,'axis_exceptional_boundary',rows)
    rows=[]
    for tolerance in (1e-9,1e-11,1e-13):
        solution=constant_shoot(tolerance,end=10.)
        for X in (6.,8.,10.):
            rows.append(dict(tolerance=tolerance,X=X,**static_response(X,solution)))
    write(folder,'axis_exceptional_static',rows)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,default=Path('results'))
    run(cli.parse_args().output)
