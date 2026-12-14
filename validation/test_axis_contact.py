"""Independent calibration, force, collision and time-resolution checks."""
from math import exp,sqrt
import unittest

import numpy as np
from scipy.integrate import quad

from solver import axis_contact as contact
from solver.axis_material import run as original_run
from solver.material import sphere,forces as original_forces


class AxisContact(unittest.TestCase):
    def test_calibrated_potentials_and_derivatives(self):
        for p in (0.,.25,.5,1.,2.,4.):
            v,s,c=contact.compression(1.,p)
            self.assertEqual((v,s,c),(0.,0.,1.))
            for d in (.04,.23,.7,.97):
                v,s,c=contact.compression(d,p)
                # Independently integrate the specified curvature from contact.
                self.assertAlmostEqual(float(v)/quad(lambda z:(z-d)*z**(-p-2),d,1,
                                                     epsabs=1e-12,epsrel=1e-12)[0],1,places=11)
                h=1e-5*d
                left=contact.compression(d-h,p)
                right=contact.compression(d+h,p)
                self.assertAlmostEqual(float((right[0]-left[0])/(2*h)/s),1,places=8)
                self.assertAlmostEqual(float((right[1]-left[1])/(2*h)/c),1,places=8)
            for E in (1.,10.,100.):
                bound=exp(contact.energy_distance_bound(E,p))
                self.assertGreaterEqual(contact.compression(bound,p)[0]+1e-12,E)
                rms=contact.rms_energy_floor(21*.175*E,p)
                self.assertAlmostEqual(float(contact.compression(rms/sqrt(7/32),p)[0])/E,1,places=11)

    def test_original_force_and_conservative_gradient(self):
        net=sphere(.5)
        rng=np.random.default_rng(307)
        q=.83*net.q0+.015*rng.normal(size=net.q0.shape)
        a,U,active,*_=contact.forces(q,net,net.bonds,1.)
        old,V,live=original_forces(q,net,net.bonds)
        np.testing.assert_allclose(a,old,rtol=3e-13,atol=5e-15)
        self.assertAlmostEqual(U,V,places=12)
        np.testing.assert_equal(active,live)
        direction=rng.normal(size=q.shape)
        direction/=np.linalg.norm(direction)
        h=1e-6
        for p in (0.,.5,2.,4.):
            force,_,_,*_=contact.forces(q,net,live,p)
            plus=contact.forces(q+h*direction,net,live,p)[1]
            minus=contact.forces(q-h*direction,net,live,p)[1]
            self.assertAlmostEqual((plus-minus)/(2*h),-float(np.sum(force*direction)),delta=2e-8)
            np.testing.assert_allclose(force.sum(axis=0),0,atol=2e-14)
            np.testing.assert_allclose(np.cross(q,force).sum(axis=0),0,atol=2e-14)

    def test_unloaded_and_original_evolution(self):
        net,frames,diag=contact.run(4.,step=.005,frames=9,unloaded=True)
        np.testing.assert_allclose(frames[-1]['q'],net.q0,atol=2e-13)
        self.assertEqual(frames[-1]['broken'],0)
        errors=[]
        for step in (.0005,.00025):
            _,frames,diag=contact.run(1.,step=step,frames=17)
            _,old,reference=original_run(.5,step=step,frames=17)
            errors.append(float(np.max(abs(frames[-1]['q']-old[-1]['q']))))
            self.assertLess(abs(diag['minimum']-reference['minimum']),1e-6)
            self.assertEqual(min(frames,key=lambda r:r['smallest'])['broken'],4)
        self.assertLess(errors[1],1e-5)
        self.assertLess(errors[1],.4*errors[0])

    def test_soft_contact_adaptive_refinement(self):
        records=[]
        for h in (.001,.0005):
            net,frames,diag=contact.run(.25,step=h,frames=17)
            records.append(diag)
            self.assertGreater(diag['subdivided'],0)
            self.assertLess(diag['min_step'],h/100)
            self.assertTrue(2e-5<diag['min_gap']<5e-5)
            self.assertLess(diag['asymmetry'],1e-10)
            minimum=min(frames,key=lambda r:r['smallest'])
            self.assertEqual((minimum['broken'],minimum['largest']),(0,55))
        self.assertLess(records[1]['rel_error'],.3*records[0]['rel_error'])
        self.assertLess(abs(records[0]['minimum']-records[1]['minimum']),2e-6)

    def test_threshold_is_not_fixed_by_linear_stiffness(self):
        for p,visible in ((1.01,True),(1.02,False)):
            _,frames,diag=contact.run(p,step=.0005,frames=17)
            self.assertEqual(diag['minimum']<.05,visible)
            duration=diag['connected_below'][.05][0]-diag['connected_below'][.05][1]
            self.assertEqual(duration>.01,visible)
            self.assertEqual(min(frames,key=lambda r:r['smallest'])['largest'],55)

    def test_divergent_force_can_have_finite_collision_time(self):
        for k in (.2,1.,5.):
            for factor in (2.25,3.,5.):
                E=k*factor
                # E=dot(d)^2/4+2k(1-sqrt(d))^2; substitute d=x^2.
                time=quad(lambda x:x/sqrt(E-2*k*(1-x)**2),0,1,
                          epsabs=1e-13,epsrel=1e-13)[0]
                self.assertAlmostEqual(contact.finite_barrier_collision(E,k),time,places=12)
                self.assertLess(time,1/(2*sqrt(E-2*k)))


if __name__=='__main__':
    unittest.main()
