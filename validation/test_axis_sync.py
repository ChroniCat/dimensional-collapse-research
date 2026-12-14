"""Independent spacetime and Jacobi tests of finite Fermi synchronization."""
from math import cosh,pi,sinh,sqrt
import unittest
import numpy as np
from scipy.integrate import solve_ivp

from solver.axis import beam
from solver.axis_finite import cloud,initial_points
from solver.axis_sync import centre,exponential,synchronize,local_minimum_coefficients
from solver.material import sphere


def hamiltonian_endpoint(time,local):
    """Canonical equations from the inverse metric, independently of Christoffels."""
    C,U,E=centre(time)
    V=np.asarray(local)@E
    tau,p,q,phi=C
    D=1+p*p+q*q
    mom=V*np.array([-D,1/D,1/D,D*cosh(tau)**2])
    def rhs(_,v):
        tau,p,q,phi,pt,pp,pq,py=v
        D=1+p*p+q*q
        A=-pt*pt+py*py/cosh(tau)**2
        force=-(pp*pp+pq*pq)+A/(D*D)
        return [-pt/D,D*pp,D*pq,py/(D*cosh(tau)**2),
                py*py*sinh(tau)/(D*cosh(tau)**3),p*force,q*force,0.]
    sol=solve_ivp(rhs,(0,1),np.r_[C,mom],method='DOP853',rtol=2e-13,atol=2e-15)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y[:4,-1]


class AxisSync(unittest.TestCase):
    def test_transported_basis_and_exponential(self):
        for t in (.1,1.2,pi/2,1.8,3.):
            C,U,E=centre(t)
            D=1+C[1]**2
            metric=np.diag([-D,1/D,1/D,D*cosh(C[0])**2])
            np.testing.assert_allclose(E@metric@E.T,np.eye(3),rtol=0,atol=2e-14)
            np.testing.assert_allclose(E@metric@U,0,rtol=0,atol=2e-14)
            self.assertAlmostEqual(U@metric@U,-1.)
            local=np.array([[.007,-.011,.013],[-.015,.008,-.002]])
            forward,_,error=exponential(t,local)
            for v,d in zip(local,forward):
                np.testing.assert_allclose(C+d,hamiltonian_endpoint(t,v),rtol=0,atol=2e-13)
            self.assertLess(error,3e-15)

    def test_exact_focus_and_initial_cloud(self):
        labels=sphere().q0
        a=.01
        starts=initial_points(labels,a)
        first=synchronize(labels,a,0.,starts=starts)
        np.testing.assert_allclose(first['q'],a*labels,atol=1e-13,rtol=0)
        exact=cloud(labels,a)
        numeric=synchronize(labels,a,pi/2,starts=starts)
        np.testing.assert_allclose(numeric['q'],exact['q'],atol=2e-13,rtol=0)
        np.testing.assert_allclose(numeric['shifts'],-exact['delta'],atol=2e-13,rtol=0)

    def test_worldline_intersections_and_small_cloud_limit(self):
        labels=sphere().q0[::9]
        for a in (.01,.001):
            starts=initial_points(labels,a)
            for t in (1.3,1.638973250701,2.7):
                f=synchronize(labels,a,t,starts=starts)
                C,_,_=centre(t)
                for p0,q0,phi,local,dt in zip(starts[:,0],starts[:,1],starts[:,2],f['q'],f['shifts']):
                    endpoint=hamiltonian_endpoint(t,local)
                    tau=C[0]+dt
                    factor=np.cos(tau)/sqrt(1+(p0*p0+q0*q0)*np.sin(tau)**2)
                    np.testing.assert_allclose(endpoint,[tau,p0*factor,q0*factor,phi],atol=3e-13,rtol=0)
                self.assertLess(f['residual'],2e-12)
        full=sphere().q0
        for t in (1.3,1.64,3.):
            a,b=(synchronize(full,s,t) for s in (.001,.0001))
            self.assertLess(b['position_error'],.11*a['position_error'])
            np.testing.assert_allclose(b['covariance'],np.diag(np.diag(b['covariance'])),atol=1e-13)

    def test_displaced_thinnest_time(self):
        q=sphere().q0
        coefficient=local_minimum_coefficients()
        for a in (.01,.001):
            t=pi/2+a*a*coefficient['shift']
            f=synchronize(q,a,t)
            self.assertAlmostEqual(f['principal'][2]/a**2,coefficient['thickness'],delta=.002)
            for offset in (-.3,.3):
                side=synchronize(q,a,pi/2+a*a*(coefficient['shift']+offset))
                self.assertGreater(side['principal'][2],f['principal'][2])
            self.assertGreater(np.min(f['singular']),0)
