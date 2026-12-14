"""Independent checks for the regular-axis quantum calculations."""
from math import atanh, cosh, exp, log, pi, sin, sqrt, tanh
from pathlib import Path
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.special import eval_legendre

from solver.axis_quantum import (axis_weights, minimal_mode, product_constants,
                                product_green, heat_trace, stress, falling_stress)


def cocycle_variation(amplitude, which):
    """Vary the integrated local heat anomaly, before using closed stress formula.

    Work in x=cos(theta). Perturb log of the dS scale, circle scale or radial
    lapse by a compactly supported polynomial. Return the action with its
    common -1/(2880*pi^2) factor removed, and the predicted variation.
    """
    points, weights=leggauss(80)
    low, high=-.65,.8
    x=(low+high)/2+points*(high-low)/2
    weights*=.5*(high-low)
    points, wtime=leggauss(5)
    t=(points[:,None]+1)/2
    wtime/=2
    bump=np.poly1d([1,-low])**4*np.poly1d([-1,high])**4
    bump/=bump((low+high)/2)
    q=[bump(x),bump.deriv()(x),bump.deriv(2)(x)]
    a,a1,a2=np.zeros((3,len(x)))
    b,b1,b2=np.log((1-x*x)/4)/2,-x/(1-x*x),-(1+x*x)/(1-x*x)**2
    c,c1=-np.log(4*(1-x*x))/2,x/(1-x*x)
    if which==0:
        a,a1,a2=[u+amplitude*v for u,v in zip((a,a1,a2),q)]
    elif which==1:
        b,b1,b2=[u+amplitude*v for u,v in zip((b,b1,b2),q)]
    else:
        c,c1=[u+amplitude*v for u,v in zip((c,c1),q)]
    sig=np.log(2/(1+x))/2
    s1,s2=-1/(2*(1+x)),1/(2*(1+x)**2)
    A,B,C=a1+t*s1,b1+t*s1,c1+t*s1
    P=np.exp(-2*c)*(a2+t*s2+A*A-A*C)
    Q=np.exp(-2*a)-np.exp(-2*c)*A*A
    M=np.exp(-2*c)*A*B
    N=np.exp(-2*c)*(b2+t*s2+B*B-B*C)
    R=-4*P+2*Q-4*M-2*N
    Riem=4*(2*P**2+Q**2+2*M**2+N**2)
    Ric=2*(-P+Q-M)**2+(-2*P-N)**2+(-N-2*M)**2
    integrand=np.exp(2*a+b+c)*(sig*(Riem-Ric)+
              R*np.exp(-2*c)*(s2+s1*(2*a1+b1-c1+2*t*s1)))
    action=float(wtime@integrand@weights)
    # Compare to the full stress minus the independently calculated product term.
    h=(1+x)/2
    product=product_constants()
    field='azimuthal' if which==0 else 'circle' if which==1 else 'radial'
    bar=product['A'] if which==0 else product['B']
    angular=2 if which==0 else 1
    density=np.array([stress(sqrt(1-hh))[field]-hh*hh*bar for hh in h])
    prediction=float(angular*2880*pi*pi*density/(1+x)**2*q[0]@weights)
    return action,prediction


class AxisQuantum(unittest.TestCase):
    def test_minimal_normalization_and_selection(self):
        for m in (0.,1.):
            for j in (0,1,2):
                for n in (0,1,3):
                    integral=quad(lambda r:r*minimal_mode(r,n,j,m)[1]**2/(1-r*r),0,1,
                                  epsabs=1e-11)[0]
                    self.assertAlmostEqual(integral,1.,delta=2e-10)
                    e,f,N=minimal_mode(1e-6,n,j,m)
                    if j==0:
                        self.assertAlmostEqual(f*f/(2*pi),axis_weights(n,m)['field_weight'],delta=1e-8)
                    elif j==1:
                        self.assertAlmostEqual(f*f/(pi*1e-12),axis_weights(n,m)['gradient_weight'],delta=5e-7)
                    else:
                        self.assertLess(abs(f/1e-6),.001)

    def test_conformal_radial_equation(self):
        # The axisymmetric product harmonic is enough to test the curvature term.
        def fourth_difference(fn,p,h=.00015):
            f=np.array([fn(p+k*h) for k in (-2,-1,0,1,2)])
            return f[2],(f[0]-8*f[1]+8*f[3]-f[4])/(12*h),(-f[0]+16*f[1]-30*f[2]+16*f[3]-f[4])/(12*h*h)
        for n in range(4):
            Lam=4*n*(n+1)+5/3
            for rho in (.1,.5,1.5,3.):
                f,df,ddf=fourth_difference(lambda x:eval_legendre(n,1-2*tanh(x)**2)/cosh(x),rho)
                r,h=tanh(rho),1/cosh(rho)**2
                # R_g=-6+4h, j=0. The field is minimally kinetic with xi=1/6.
                self.assertAlmostEqual(ddf+(2*r+h/r)*df+(Lam*h+1-2*h/3)*f,0.,delta=2e-6)

    def test_zeta_trace_and_differentiation(self):
        c=product_constants()
        self.assertAlmostEqual(c['zeta0'],17/360,places=14)
        self.assertAlmostEqual(2*(c['A']+c['B']),c['heat_trace_anomaly'],delta=2e-13)
        for size,key in ((0,'derivative_a'),(1,'derivative_b')):
            step=3e-4
            def zp(e):
                a,b=(exp(e),.5) if size==0 else (1.,.5*exp(e))
                return product_constants(a,b)['zeta_prime']
            fd=(zp(-2*step)-8*zp(-step)+8*zp(step)-zp(2*step))/(12*step)
            self.assertAlmostEqual(fd,c[key],delta=2e-8)
        for cutoff in (.0025,.005,.02):
            alt=product_constants(split=cutoff)
            self.assertAlmostEqual(alt['A'],c['A'],delta=8e-13)
            self.assertAlmostEqual(alt['B'],c['B'],delta=8e-13)

    def test_conservation_trace_axis(self):
        for mu in (.5,1.,2.):
            for r in (.001,.05,.3,.7,.95):
                h=1-r*r
                step=2e-5*min(r,1-r)
                vals=[stress(r+k*step,mu) for k in (-2,-1,0,1,2)]
                dB=(vals[0]['radial']-8*vals[1]['radial']+8*vals[3]['radial']-vals[4]['radial'])/(12*step)
                C=vals[2]
                self.assertAlmostEqual(h*dB+2*r*(C['radial']-C['azimuthal'])+
                                       h/r*(C['radial']-C['circle']),0.,delta=2e-10)
                # Independent geometric anomaly in the original metric.
                curvature2=12-16*h+40*h*h
                ricci2=12-16*h+6*h*h
                lapR=-16*h*h
                self.assertAlmostEqual(C['trace'],(curvature2-ricci2+lapR)/(2880*pi*pi),delta=2e-13)
        at_axis=stress(0)
        self.assertEqual(at_axis['radial'],at_axis['circle'])
        self.assertAlmostEqual(stress(1)['energy'],-pi*pi/(90*(2*pi)**4),delta=1e-15)

    def test_anomaly_variation(self):
        for which in range(3):
            e=3e-5
            approx=(cocycle_variation(e,which)[0]-cocycle_variation(-e,which)[0])/(2*e)
            self.assertAlmostEqual(approx,cocycle_variation(0,which)[1],delta=4e-7)

    def test_green_kernel(self):
        for cutoff in (.1,.03):
            scalar=quad(lambda t:heat_trace(t)[0]/(4*pi*pi),cutoff,30,epsabs=2e-11)[0]
            self.assertAlmostEqual(product_green(cutoff),scalar,delta=1e-11)
            self.assertGreater(product_green(cutoff,1.,-.3),0.)
        # Local four-dimensional coefficient. No subtraction and no renormalized claim.
        scale=.002
        coefficient=16*pi*pi*scale*scale*heat_trace(scale)[0]/(4*pi*pi)
        self.assertAlmostEqual(coefficient,1.,delta=1e-5)

    def test_falling_observer(self):
        for t in (0.,.5,pi/2,2.,pi):
            f=falling_stress(t)
            r=stress(f['r'])
            trace=-f['energy']+f['radial']+f['azimuthal']+f['circle']
            self.assertAlmostEqual(trace,f['trace'],delta=2e-15)
            inv=f['energy']**2+f['radial']**2-2*f['flux_magnitude']**2
            self.assertAlmostEqual(inv,r['energy']**2+r['radial']**2,delta=2e-15)
            self.assertAlmostEqual(f['energy'],falling_stress(pi-t)['energy'],delta=1e-13)
        at=falling_stress(pi/2)
        self.assertLess(at['energy'],7*at['static_energy'])
        self.assertGreater(at['energy'],-.01)


if __name__ == '__main__':
    unittest.main()
