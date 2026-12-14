"""Dynamical checks with independent evolution and strict capture margins."""
import unittest
from math import exp, log, sqrt

import numpy as np
from scipy.integrate import solve_ivp

from solver.casimir_stabilization import CasimirModel
from solver.radion_capture import integrate, rhs, separatrix
from solver.effective_dimension import lift_controls


class CaptureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model=CasimirModel();cls.path=integrate(cls.model,end_time=500.)

    def test_lyapunov_identity(self):
        for u,v in [(-.3,.02),(0.,-.02),(.2,-.03),(1.,.001),(log(100),-100.)]:
            U,Up,_=self.model.potential(u);h=sqrt(v*v+U)
            du,dv=rhs(self.model)(0,[u,v])
            self.assertAlmostEqual(2*v*dv+Up*du,-4*h*v*v,delta=2e-10*max(1,h*v*v))

    def test_strict_compact_sublevels(self):
        self.assertEqual([g['gate'] for g in self.path['gates']],['barrier','radius_1.05'])
        for gate in self.path['gates']:
            u,v=self.path['solution'].sol(gate['time']+1)[:2]
            e=v*v+self.model.potential(u)[0]
            self.assertLess(u,self.model.barrier_u)
            self.assertLess(e,.999*gate['threshold'])
        self.assertGreater(self.path['solution'].y[2,-1],0.)

    def test_outside_velocity_window(self):
        for v in (-30.,-800.):
            x=integrate(self.model,initial_velocity=v,end_time=500.)
            self.assertFalse(x['captured'])
            self.assertGreater(x['solution'].y[0,-1],self.model.barrier_u)
            self.assertGreater(x['solution'].y[1,-1],0.)

    def test_already_captured_initial_state(self):
        x=integrate(self.model,initial_radius_ratio=1.001,initial_velocity=0.,end_time=10.)
        self.assertTrue(x['captured'])
        self.assertEqual(x['gates'][0]['time'],0.)
        self.assertEqual(x['gates'][0]['origin'],'initial strict sublevel')

    def test_independent_hubble_representation(self):
        m=self.model;u0=log(100);v0=-100.;h0=sqrt(v0*v0+m.potential(u0)[0])
        z0=m.potential(u0)[0]/(h0-v0)
        def fun(t,y):
            u,v,z=y;Up=m.potential(u)[1]
            return [v,2*v*v-2*z*v-Up/2,-2*v*z-Up/2]
        s=solve_ivp(fun,(0,500),[u0,v0,z0],rtol=2e-12,atol=[2e-14,2e-14,2e-18],
                    method='DOP853',dense_output=True)
        self.assertTrue(s.success)
        for t in (.1,10.,100.,250.,500.):
            u,v,z=s.sol(t);ref=self.path['solution'].sol(t)
            self.assertLess(abs(u-ref[0]),2e-9)
            self.assertLess(abs(v-ref[1]),2e-9)
            e=v*v+m.potential(u)[0]
            self.assertLess(abs((z-v)**2/e-1),2e-8)

    def test_lift_curvature_from_independent_derivative(self):
        # Directly differentiate the lifted Hubble rates with respect to 4D
        # proper time, instead of reusing the supplied A/B polynomial.
        t=12.;dt=1e-3;s=self.path['solution'];m=self.model;eps=1e-11
        def hubbles(tt):
            u,v=s.sol(tt)[:2];h=sqrt(v*v+m.potential(u)[0])
            return eps*exp(u)*np.array([h-v,v])
        u,v=s.sol(t)[:2];U,Up,_=m.potential(u);h=sqrt(v*v+U)
        H=hubbles(t)
        derivative=(hubbles(t+dt)-hubbles(t-dt))/(2*dt)*eps*exp(u)
        ac=derivative+H*H
        components=[ac[0],ac[1],H[0]*H[0],H[0]*H[1]]
        R=m.radius_m*exp(u)
        independent=R*R*max(map(abs,components))
        provided=lift_controls(u,v,h,Up,eps,m.radius_m)['curvature_radius_squared']
        self.assertLess(abs(provided/independent-1),2e-7)


if __name__=='__main__':unittest.main()
