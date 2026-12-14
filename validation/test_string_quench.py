"""Checks of frame, anomaly balance, oscillator evolution and winding bounds."""
from fractions import Fraction as F
from math import exp, sqrt
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from solver.string_quench import Quench, oscillator_mode, winding_bound


class StringQuenchTests(unittest.TestCase):
    def test_exact_central_charge_transfer(self):
        # V_-=-1/(alpha' beta) follows from q beta=sqrt(2)/alpha'.
        for a,b in [(F(1),F(1)),(F(2,3),F(7,5)),(F(13),F(2,7))]:
            vp,vm=b/4,-1/(a*b)
            norm=-2*vp*vm-a*b*b*vm*vm/4
            self.assertEqual(norm,1/(4*a))
            self.assertEqual(6*a*norm,F(3,2))
            self.assertEqual(F(26)-F(3,2)+6*a*norm,26)
            self.assertEqual(F(15)-F(3,2)+6*a*norm,15)

    def test_late_minkowski_frame(self):
        for a,b in [(.25,3.),(1.,1.),(4.,.3)]:
            q=Quench(a,b);B=b*sqrt(a)/2;A=1/B
            J=np.array([[0,A],[B,-A]])
            pulled=J.T@np.diag([-1.,1.])@J
            metric=np.array([[a*b*b/4,-1.],[-1.,0.]])
            np.testing.assert_allclose(pulled,metric,atol=2e-14)
            for xp,xm in [(1.,2.),(-5.,.3)]:
                t,s=q.late_frame(xp,xm);xp2,xm2=q.inverse_frame(t,s)
                self.assertAlmostEqual(xp,xp2);self.assertAlmostEqual(xm,xm2)
                oldphi=q.phi0-q.q*xm/sqrt(2)+b*xp/4
                self.assertAlmostEqual(oldphi,q.late_state(t,s)['dilaton'])

    def test_uniform_permanent_gate_and_weak_coupling(self):
        q=Quench();gate=q.uniform_worldsheet_gate(-10.,1000.)
        for t in [gate,gate+1,gate+20]:
            for s in [-10.,-5.,0.]:
                state=q.late_state(t,s)
                self.assertGreaterEqual(state['log_worldsheet_mass'],np.log(1000)-2e-14)
                self.assertLessEqual(state['string_coupling'],1.00000001e-6)
                self.assertEqual(state['string_coupling'],q.late_state(0.,s)['string_coupling'])

    def test_oscillator_against_ode(self):
        for rate,mu in [(1.,1.),(.7,1.3)]:
            def fun(t,y):return [y[1],-mu*mu*exp(2*rate*t)*y[0]]
            s=solve_ivp(fun,(0.,4.),[1.,0.],method='DOP853',rtol=2e-12,atol=2e-14,dense_output=True)
            t=np.linspace(0,4,81);exact=oscillator_mode(t,rate,mu)
            np.testing.assert_allclose(s.sol(t)[0],exact['y'],rtol=3e-9,atol=3e-11)
            np.testing.assert_allclose(s.sol(t)[1],exact['velocity'],rtol=3e-9,atol=3e-9)

    def test_excitation_energy_does_not_disappear(self):
        result=oscillator_mode(np.linspace(6.,7.,101))
        self.assertTrue(np.all(result['energy']>100.))
        self.assertLess(np.max(abs(result['adiabatic_action']/result['asymptotic_action']-1)),.003)

    def test_winding_and_dimension_count(self):
        self.assertEqual(winding_bound([4]*6,[1,0,0,0,0,0]),13.)
        self.assertEqual(winding_bound([4]*6,[1,-2,0,0,0,0]),77.)
        c=Quench().central_charge()
        self.assertEqual(c['target_spatial_initial']-6,3)
        self.assertEqual(c['target_spatial_final']-6,2)
        with self.assertRaises(ValueError):winding_bound([4]*6,[0]*6)
        with self.assertRaises(ValueError):winding_bound([4]*6,[.5,0,0,0,0,0])


if __name__=='__main__':unittest.main()
