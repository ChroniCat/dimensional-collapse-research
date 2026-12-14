"""Cross-check the four regular-axis quantum tables without the generator."""
import argparse
from itertools import product
from math import cos, log, pi, sqrt
from pathlib import Path

from validation.audit import require
from validation.audit_round3 import close, index, read


def audit(folder):
    folder=Path(folder)
    constants=read(folder,'axis_quantum_constants',4,
                   'a b split zeta0 zeta_prime derivative_a derivative_b A B heat_trace_anomaly')
    tab=index(constants,'split',[(v,) for v in (.0025,.005,.01,.02)])
    for c in constants:
        require(c['a']==1 and c['b']==.5,'product geometry')
        close(c['zeta0'],17/360,'product heat coefficient')
        close(c['heat_trace_anomaly'],17/(1440*pi*pi),'product anomaly')
        close(2*(c['A']+c['B']),c['heat_trace_anomaly'],'product scaling',rel=1e-9)
        for key in ('A','B','zeta_prime'):
            close(c[key],tab[.01,][key],'integration split '+key,rel=3e-9)
        close(c['A'],c['derivative_a']/(16*pi*pi),'first radius variation')
        close(c['B'],c['derivative_b']/(16*pi*pi),'second radius variation')

    radii=(0.,1e-6,1e-4,.001,.01,.02,.05,.1,.2,.3,.5,.7,.9,.99,.9999,1.)
    rows=read(folder,'axis_quantum_stress',48,
              'r h mu energy azimuthal radial circle trace anomaly transverse_difference')
    states=index(rows,'mu r',product((.5,1.,2.),radii))
    for (mu,r),v in states.items():
        h=1-r*r
        close(v['h'],h,'radius relation')
        close(v['energy'],-v['azimuthal'],'de Sitter invariant stress')
        close(v['trace'],-v['energy']+v['azimuthal']+v['radial']+v['circle'],'trace sum')
        close(v['anomaly'],h*h/(160*pi*pi),'local heat anomaly')
        close(v['trace'],v['anomaly'],'renormalized trace')
        gap=(1-h)*(1+3*h)/(360*pi*pi)
        close(v['transverse_difference'],gap,'transverse pressure',tol=1e-13)
        close(v['radial']-v['circle'],gap,'pressure difference')
        if mu != 1.:
            shift=h*h*log(mu)/(96*pi*pi)
            base=states[1.,r]
            close(v['azimuthal']-base['azimuthal'],shift,'scale dS')
            close(v['radial']-base['radial'],-shift,'scale radial')
            close(v['circle']-base['circle'],-shift,'scale circle')
        if r == 0:
            close(v['radial'],v['circle'],'axis rotational equality')
        if r == 1:
            close(v['energy'],-1/(1440*pi*pi),'asymptotic Casimir')
            close(v['circle'],3*v['energy'],'asymptotic pressure')
    c=tab[.01,]
    center=states[1.,0.]
    close(center['azimuthal'],c['A']+1/(180*pi*pi),'axis product match')
    close(center['radial'],c['B']-1/(120*pi*pi),'axis radial match')

    modes=read(folder,'axis_quantum_modes',12,
               'n mass field_eigen gradient_eigen field_weight gradient_weight')
    index(modes,'mass n',product((0.,1.),range(6)))
    for v in modes:
        n,m=v['n'],v['mass']
        a,b=sqrt(1+m*m),sqrt(2+m*m)
        close(sqrt(v['field_eigen']),2*n+1+a,'minimal field mass')
        close(sqrt(v['gradient_eigen']),2*n+2+b,'minimal gradient mass')
        close(pi*v['field_weight'],2*n+1+a,'field normalization')
        close(pi*v['gradient_weight'],2*(2*n+2+b)*(n+1)*(n+1+b),'gradient normalization')

    green=read(folder,'axis_quantum_green',15,'cutoff r product_green original_green')
    g=index(green,'r cutoff',product((0.,.2,.6),(.2,.1,.05,.025,.0125)))
    for r in (0.,.2,.6):
        prev=0
        for t in (.2,.1,.05,.025,.0125):
            v=g[r,t]
            require(v['product_green']>prev,'positive heat accumulation')
            prev=v['product_green']
            close(v['original_green'],sqrt(1-r*r)*prev,'two-point conformal weight')
    fall=read(folder,'axis_quantum_fall',61,
              'proper r gamma static_energy energy radial azimuthal circle flux_magnitude trace')
    for i,f in enumerate(fall):
        t=i*pi/60
        u=.9/sqrt(.19)*cos(t)
        r=abs(u)/sqrt(1+u*u)
        h=1-r*r
        close(f['proper'],t,'fall time')
        close(f['r'],r,'fall radius')
        close(f['gamma'],sqrt(h/.19),'fall Lorentz factor')
        close(f['static_energy'],-f['azimuthal'],'static energy')
        B=f['radial']-f['energy']-f['azimuthal']
        close(B,h*h*c['B']+(2+4*h-30*h*h+15*h*h*log(h))/(2880*pi*pi),
              'inverse boosted pressure')
        gap=B-f['azimuthal']
        s2=max(0,f['gamma']**2-1)
        close(f['energy'],f['static_energy']+s2*gap,'observed energy',tol=2e-12)
        close(f['flux_magnitude'],sqrt(s2)*f['gamma']*abs(gap),'boosted flux',tol=2e-10)
        close(-f['energy']+f['radial']+f['azimuthal']+f['circle'],f['trace'],'boosted trace')
        close(f['energy'],fall[-1-i]['energy'],'time reflected energy')
    print('Regular-axis quantum audit passed for 140 rows in five tables')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,nargs='?',default=Path('results'))
    audit(parser.parse_args().folder)
