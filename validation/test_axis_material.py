"""Force evolution, symmetry, the free limit and convergence on the smooth axis."""
from math import pi,asin
import unittest

import numpy as np

from solver.axis import beam
from solver.axis_material import run,tide
from solver.material import forces


class AxisMaterial(unittest.TestCase):
    def test_curvature_and_free_limit(self):
        times=np.linspace(0,pi,37)
        for t,K in zip(times,tide(times)):
            b=beam(t)
            np.testing.assert_allclose(K,[b['K'+s] for s in 'xyz'],atol=3e-14)
        net,frames,d=run(0.,step=.002,frames=33)
        for f in frames:
            b=beam(f['proper'])
            np.testing.assert_allclose(f['q'],net.q0*[b[s] for s in 'XYZ'],atol=7e-5)
        for e,v in d['below'].items():
            self.assertAlmostEqual(v[0],2*asin(e),delta=2e-6)
        self.assertLess(d['minimum'],3e-7)
        self.assertLess(frames[-1]['order_x'],-.999)

    def test_unloaded(self):
        net,frames,d=run(2.,step=.005,frames=9,unloaded=True)
        np.testing.assert_allclose(frames[-1]['q'],net.q0,atol=1e-13)
        self.assertFalse(frames[-1]['broken'])
        self.assertLess(d['max_speed'],1e-12)
        self.assertLess(d['peak_repulsion'],1e-12)

    def test_reflections_and_hessian_bound(self):
        net,frames,d=run(2.,step=.002,frames=17)
        for f in frames:
            # Reflection orbits must stay in their original octants.
            self.assertGreaterEqual(np.min(f['q']*net.q0),-1e-13)
            np.testing.assert_allclose(f['q'].mean(axis=0),0,atol=1e-13)
            self.assertGreater(f['smallest'],.17)
        self.assertLess(d['asymmetry'],1e-11)
        # On one compressed pair the largest force derivative is k / d^3.
        q=net.q0*.7
        h=1e-6
        f0=forces(q,net,net.bonds)[0]
        direction=np.random.default_rng(31).normal(size=q.shape)
        direction/=np.linalg.norm(direction)
        df=(forces(q+h*direction,net,net.bonds)[0]-f0)/h
        from scipy.spatial.distance import pdist
        distances=pdist(q)
        k=np.where(distances<1,net.stiffness/distances**3,net.stiffness*net.bonds)
        degree=np.bincount(net.i,k,len(q))+np.bincount(net.j,k,len(q))
        self.assertLess(np.linalg.norm(df),2*degree.max())

    def test_weak_refinement_and_delayed_minimum(self):
        a=[]
        for h in (.001,.0005):
            _,f,d=run(.5,step=h,frames=17)
            a.append(d)
            self.assertGreater(d['at_minimum'],pi/2+.06)
            self.assertTrue(.048<d['minimum']<.05)
            self.assertTrue(.016<d['below'][.05][0]<.019)
            self.assertEqual(f[-1]['broken'],216)
            self.assertEqual(f[-1]['largest'],1)
        self.assertLess(a[1]['rel_error'],.35*a[0]['rel_error'])
        self.assertLess(abs(a[1]['minimum']-a[0]['minimum']),1e-5)


if __name__=='__main__':
    unittest.main()
