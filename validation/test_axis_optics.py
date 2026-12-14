"""Independent Hamilton rays and emission-clock tests for the camera map."""
import unittest
from itertools import product
from math import acosh,atanh,cos,cosh,pi,sin,sinh,sqrt
import numpy as np
from scipy.integrate import solve_ivp

from solver.axis_finite import initial_points
from solver.axis_optics import image,ray,reception,focus_coefficients
from solver.material import sphere


def backwards(received,emitted,sky,angle=.05):
    """Canonical null Hamilton flow for the original metric, using tau as clock."""
    m=np.array([-1.,-sky[0],-sky[1],-cosh(received)*sky[2]])
    initial=np.r_[0.,0.,angle,m]
    def rhs(t,y):
        p,q,phi,pt,px,pq,pf=y
        D,ch=1+p*p+q*q,np.cosh(t)
        velocity=np.array([-pt/D,D*px,D*pq,pf/(D*ch*ch)])
        f=-(px*px+pq*pq)+(-pt*pt+pf*pf/ch**2)/D**2
        force=np.array([pf*pf*np.sinh(t)/(D*ch**3),p*f,q*f,0.])
        return np.r_[velocity[1:],force]/velocity[0]
    sol=solve_ivp(rhs,(received,emitted),initial,method='DOP853',rtol=2e-12,atol=2e-14)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y[:,-1]


class AxisOptics(unittest.TestCase):
    def test_original_null_geodesics_and_frequency(self):
        labels=sphere().q0
        starts=initial_points(labels,.001)
        for time in (0.,1.2,pi/2,1.9,pi):
            result=image(labels,.001,time,starts=starts)
            for n in (0,17,27,54):
                event=result['events'][n]
                actual=backwards(result['received'],event[0],result['skies'][n])
                np.testing.assert_allclose(actual[:3],event[1:],rtol=0,atol=3e-11)
                p0,q0,_=starts[n]
                ci=sqrt(1+p0*p0+q0*q0)
                den=sqrt(1+(p0*p0+q0*q0)*sin(event[0])**2)
                velocity=np.array([den*den/ci,-p0*ci*sin(event[0])/den,
                                   -q0*ci*sin(event[0])/den,0.])
                frequency=-1/(actual[3:]@velocity)
                self.assertAlmostEqual(frequency,result['frequency'][n],delta=2e-11)

    def test_focus_coefficients_from_independent_integer_moments(self):
        labels=np.array([q for q in product(range(-3,4),repeat=3)
                         if sum(q)%2==0 and sum(v*v for v in q)<=9],float)/sqrt(2)
        S=np.mean(labels[:,1]**2)
        T=np.mean(labels[:,1]**2*labels[:,2]**2)
        for angle in (.025,.05,.1):
            expected=(.9*sqrt(.19*S)/sin(angle),sqrt(.19*T)/sin(angle),sqrt(T/S)/.9)
            c=focus_coefficients(angle)
            np.testing.assert_allclose([c[k] for k in ('horizontal','vertical','aspect')],expected,rtol=3e-15)
            for a in (.003,.001,.0001):
                r=image(labels,a,pi/2,angle)
                actual=np.r_[r['rms'][1]/a,r['rms'][0]/a**2,r['aspect']/a]
                self.assertLess(max(abs(actual/expected-1)),350*a*a)
                self.assertLess(r['null_norm'],2e-11)

    def test_emission_clock_and_axis_source_control(self):
        start=np.array([1.6,.15,.007])
        angle=.05
        def arrival(te):
            R2=start[:2]@start[:2]
            radius=sqrt(R2)*abs(cos(te))/sqrt(1+R2*sin(te)**2)
            beta=np.arctan(radius)
            A=cosh(te)*cos(start[2]-angle);B=sinh(te)
            disc=A*A-B*B
            return atanh(B/A)+acosh(cosh(beta)/sqrt(disc))
        for t in (.3,pi/2,2.6):
            to=arrival(t)
            _,_,g=ray(t,to,start,angle)
            dt=1e-5
            d=(arrival(t-2*dt)-8*arrival(t-dt)+8*arrival(t+dt)-arrival(t+2*dt))/(12*dt)
            ut=(1+(start[:2]@start[:2])*sin(t)**2)/sqrt(1+start[:2]@start[:2])
            self.assertAlmostEqual(g,1/(d*ut),delta=3e-9)
        te=.8
        to=np.arcsinh(np.tan(np.arctan(np.sinh(te))+angle))
        _,n,g=ray(te,to,[0.,0.,0.],angle)
        np.testing.assert_allclose(n,[0,0,-1],atol=2e-14)
        self.assertAlmostEqual(g,cosh(te)/cosh(to),delta=2e-14)

    def test_reception_order_and_horizon(self):
        times=[reception(t) for t in np.linspace(0,pi,33)]
        self.assertTrue(np.all(np.diff(times)>0))
        with self.assertRaises(ValueError):
            reception(pi,.1)
        with self.assertRaises(ValueError):
            image(sphere().q0,0,pi/2)
        with self.assertRaises(ValueError):
            reception(pi/2,0)


if __name__=='__main__':
    unittest.main()
