"""Audit exceptional-harmonic tables without importing their generator."""
import argparse
from itertools import product
from math import asinh,cosh,exp,gamma,sqrt,tanh
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import hyp2f1
from solver.axis_stability import remainder
from validation.audit import require
from validation.audit_round3 import read,index,close


def projected(X):
    R=exp(X);nu=sqrt(2);b=2+nu
    x,h=R*R/(1+R*R),1/(1+R*R)
    f=R/(1+R*R)**(b/2)
    return np.array([nu*(1-b*x/2)*f/h,nu*f/h,
                     -(1-b*x)*f/sqrt(2*x*h),-f/(x*h)])


def form_density(X):
    """Independent five-point derivative of the explicit projected profile."""
    R=exp(X);x,h=R*R/(1+R*R),1/(1+R*R)
    step=.001
    z=projected(X)
    dz=(-projected(X+2*step)+8*projected(X+step)-8*projected(X-step)
        +projected(X-2*step))/(12*step)
    scale=np.array([1.,1.,1.,sqrt(x*(1+x)/2)])
    logder=np.array([x,x,x,x+h*(1+2*x)/(1+x)])
    a=scale*(dz+logder*z)
    z=scale*z
    return (a@a+z@remainder(x,1)@z)/h


def audit(folder):
    folder=Path(folder)
    orbit=read(folder,'axis_exceptional_embedding',9,
               'rho chi psi field radial_vector slice_vector scalar_curvature trace killing')
    index(orbit,'rho',[(q,) for q in (0,.1,.25,.5,1,2,4,6,8)])
    for row in orbit:
        r,h=tanh(row['rho']),1/cosh(row['rho'])**2
        values=(2*h,-3*h,sqrt(2)*r*sqrt(h),2*r,2+h,-16*r*r*h,4*h,(1-h*h)/4)
        for key,value in zip(list(row)[1:],values):
            close(row[key],value,'embedding '+key)
    boundary=read(folder,'axis_exceptional_boundary',8,
                  'X rho f radial_vector angular_vector alpha J field D trace norm_density '
                  'form_density form_integral form_scaled moment moment_exact')
    index(boundary,'X',[(i,) for i in range(1,9)])
    nu=sqrt(2);b=2+nu
    A=gamma(nu)/gamma(1+nu/2)**2
    for row in boundary:
        X=row['X'];R=exp(X)
        x,h=R*R/(1+R*R),1/(1+R*R)
        f=R/(1+R*R)**(b/2)
        close(row['rho'],asinh(R),'radial coordinate')
        close(row['f'],f,'small Lie slice generator')
        close(row['radial_vector'],-(1-b*x)*f/(h*sqrt(x)),'small radial generator')
        close(row['angular_vector'],-f/(x*h),'small angular generator')
        z=projected(X)
        for key,value in zip(('alpha','J','field','D'),z):
            close(row[key],value,'small Lie '+key)
        close(row['trace'],b*b*f,'trace source')
        close(row['norm_density'],x*(sum(z[:3]**2)+x*(1+x)*z[3]**2/2),'norm density')
        close(row['form_density'],form_density(X),'independent ordinary form',rel=2e-8)
        integral=quad(form_density,0,X,epsabs=1e-8,epsrel=2e-8)[0]
        close(row['form_integral'],integral,'ordinary form integral',rel=2e-8)
        close(row['form_scaled'],integral*exp(-(4-2*nu)*X),'scaled form',rel=2e-8)
        # Lagrange identity evaluates the finite-cutoff moment at the endpoint,
        # independently of the generator's quadrature of its positive integrand.
        ap,bp=1+nu/2,1-nu/2
        F=hyp2f1(ap,bp,2,-R*R)
        u=R*F
        du=F-ap*bp*R*R*hyp2f1(ap+1,bp+1,3,-R*R)
        moment=R*(1+R*R)*f*(du-u*(1-b*x)/R)
        close(row['moment'],moment,'finite moment Wronskian',rel=2e-9)
        close(row['moment_exact'],2*nu*A,'nonzero limiting moment')
    last=boundary[-1]
    require(0<last['moment_exact']-last['moment']<1e-6,'positive moment convergence')
    require(abs(last['form_scaled']-4*(2-nu))<.002,'divergent form asymptotic')
    require(all(a['form_integral']<b['form_integral'] and
                a['norm_density']>b['norm_density'] for a,b in zip(boundary,boundary[1:])),
            'form grows while norm tail decays')
    static=read(folder,'axis_exceptional_static',9,
                'tolerance X radion_psi radion_field log_psi log_field determinant conditioned_log')
    grid=index(static,'tolerance X',product((1e-9,1e-11,1e-13),(6,8,10)))
    for row in static:
        A,C,B,D=(row[k] for k in ('radion_psi','radion_field','log_psi','log_field'))
        close(row['determinant'],A*D-C*B,'static response determinant',rel=2e-9)
        close(row['conditioned_log'],B-A/C*D,'conditioned BF log response',rel=2e-9)
        require(.8105<row['determinant']<.8106 and 1.1074<row['conditioned_log']<1.1076,
                'static numerical response range; not an analytic proof')
    for X in (6,8,10):
        for key in list(static[0])[2:]:
            close(grid[1e-9,X][key],grid[1e-13,X][key],'response tolerance refinement '+key,
                  rel=4e-8,tol=1e-8)
    require(abs(grid[1e-13,8]['determinant']-grid[1e-13,10]['determinant'])<2e-6,
            'outer cutoff response convergence')
    print('Axis exceptional audit passed: 9 embedding, 8 boundary and 9 static records; '
          'static determinant remains numerical evidence')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path,default=Path('results'),nargs='?')
    audit(cli.parse_args().folder)
