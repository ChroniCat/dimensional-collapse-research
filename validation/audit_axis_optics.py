"""Audit retarded events by the original metric and independent Hamilton rays."""
import argparse
from itertools import product
from math import acos,acosh,atanh,cos,cosh,pi,sin,sinh,sqrt
from pathlib import Path
import numpy as np

from validation.audit import require
from validation.audit_round3 import read,index,close
from validation.audit_axis_sync import initial,endpoint
from validation.test_axis_optics import backwards


def audit(folder):
    folder=Path(folder)
    history=read(folder,'axis_optics_history',34,
                 'frame proper emitted received spacing angle minor major aspect emission_span '
                 'frequency_min frequency_max residual null_norm fermi_X fermi_Y fermi_Z')
    points=read(folder,'axis_optics_points',1870,
                'frame node tau p q phi sky_p sky_q sky_phi u v frequency fermi_x fermi_y fermi_z fermi_tau')
    focus=read(folder,'axis_optics_focus',18,
               'angle spacing received horizontal vertical aspect_scaled predicted_horizontal '
               'predicted_vertical predicted_aspect predicted_frequency frequency_min frequency_max residual null_norm')
    index(history,'frame',[(i,) for i in range(34)])
    index(points,'frame node',product(range(34),range(55)))
    labels=np.array([q for q in product(range(-3,4),repeat=3)
                     if sum(q)%2==0 and sum(v*v for v in q)<=9],float)/sqrt(2)
    starts=initial(labels,.001)  # Independent spatial Hamilton exponential.
    ci,ui=1/sqrt(.19),.9/sqrt(.19)
    prior=-float('inf')
    for frame,h in enumerate(history):
        require(h['spacing']==.001 and h['angle']==.05,'fixed camera configuration')
        t=min(h['proper'],pi)
        te=np.arctan2(sin(t),ci*cos(t))
        close(h['emitted'],te,'central emission clock',tol=5e-12)
        require(h['received']>prior and h['received']>te,'causal reception order')
        prior=h['received']
        to,angle=h['received'],h['angle']
        beta=np.arctan(ui*abs(cos(t)))
        Z=-sinh(to)*sinh(te)+cosh(to)*cosh(te)*cos(angle)
        close(Z,cosh(beta),'central conformal null connection',tol=3e-11)
        P=-cosh(to)*sinh(te)+sinh(to)*cosh(te)*cos(angle)
        nx=sinh(beta)*np.sign(cos(t))/P
        ny=-cosh(te)*sin(angle)/P
        aim=np.array([nx,0,ny])
        e1=np.array([-ny,0,nx])
        rows=sorted([r for r in points if r['frame']==frame],key=lambda r:r['node'])
        xy=[];frequencies=[];clocks=[]
        for n,r in enumerate(rows):
            tau,p,q,phi=(r[k] for k in ('tau','p','q','phi'))
            R0=np.linalg.norm(starts[n,:2]);c0=sqrt(1+R0*R0)
            den=sqrt(1+R0*R0*sin(tau)**2)
            np.testing.assert_allclose([p,q,phi],np.r_[starts[n,:2]*cos(tau)/den,starts[n,2]],
                                       rtol=0,atol=4e-12)
            b=np.arctan(sqrt(p*p+q*q))
            Z=-sinh(to)*sinh(tau)+cosh(to)*cosh(tau)*cos(phi-angle)
            close(Z,cosh(b),'node conformal null connection',tol=3e-11)
            direction=np.array([r[k] for k in ('sky_p','sky_q','sky_phi')])
            close(direction@direction,1.,'unit celestial direction',tol=8e-12)
            pixels=np.array([direction@e1,direction[1]])/(direction@aim)
            np.testing.assert_allclose([r['u'],r['v']],pixels,rtol=2e-9,atol=2e-11)
            require(tau<to and r['frequency']>0,'future light ray and positive frequency')
            xy.append([r['u'],r['v']]);frequencies.append(r['frequency']);clocks.append(tau)
            if n in (0,54):
                # Reconstruct the actual ray in the original, non-product metric.
                end=backwards(to,tau,direction)
                np.testing.assert_allclose(end[:3],[p,q,phi],rtol=0,atol=8e-11)
                U=np.r_[den*den/c0,-starts[n,:2]*c0*sin(tau)/den,0.]
                close(r['frequency'],-1/(end[3:]@U),'Hamilton frequency transfer',tol=1e-10)
        centered=np.array(xy)-np.mean(xy,axis=0)
        rms=np.sqrt(np.linalg.eigvalsh(centered.T@centered/55))
        close(h['minor'],rms[0],'image minor RMS',tol=2e-14)
        close(h['major'],rms[1],'image major RMS',tol=2e-14)
        close(h['aspect'],rms[0]/rms[1],'angular aspect')
        close(h['emission_span'],max(clocks)-min(clocks),'emission time span',tol=8e-12)
        close(h['frequency_min'],min(frequencies),'frequency minimum')
        close(h['frequency_max'],max(frequencies),'frequency maximum')
        require(h['residual']<1e-11 and h['null_norm']<1e-10,'stored shooting controls')
        qF=np.array([[r[k] for k in ('fermi_x','fermi_y','fermi_z')] for r in rows])
        scatter=(qF-qF.mean(axis=0)).T@(qF-qF.mean(axis=0))/(48e-6)
        for k,v in zip(('fermi_X','fermi_Y','fermi_Z'),np.sqrt(np.diag(scatter))):
            close(h[k],v,'simultaneous shape '+k,tol=2e-10)
        tauF=np.array([r['fermi_tau'] for r in rows])
        scale=np.cos(tauF)/np.sqrt(1+(starts[:,:2]**2).sum(axis=1)*np.sin(tauF)**2)
        targets=np.column_stack([tauF,starts[:,:2]*scale[:,None],starts[:,2]])
        np.testing.assert_allclose(endpoint(t,qF),targets,rtol=0,atol=5e-12)
    index(focus,'angle spacing',product((.025,.05,.1),(.01,.003,.001,.0003,.0001,.00001)))
    S,T=48/55,7/11
    for r in focus:
        a,alpha=r['spacing'],r['angle']
        expected=(.9*sqrt(.19*S)/sin(alpha),sqrt(.19*T)/sin(alpha),sqrt(T/S)/.9)
        for key,value in zip(('horizontal','vertical','aspect'),expected):
            close(r['predicted_'+key],value,'analytic optical coefficient '+key)
        for key,value in zip(('horizontal','vertical','aspect_scaled'),expected):
            require(abs(r[key]/value-1)<350*a*a+2e-8,'focus asymptotic '+key)
        close(r['predicted_frequency'],cosh(pi/2)/(ci*cosh(r['received'])),'central Doppler factor')
        require(r['frequency_min']<r['predicted_frequency']<r['frequency_max'],'frequency spread around centre')
    print('Optics audit passed: 34 images, 1870 emission events, 18 focus controls, '
          '68 independent original-metric null rays and all Fermi frames')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path,nargs='?',default=Path('results'))
    audit(cli.parse_args().folder)
