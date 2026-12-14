"""Check finite-cloud synchronization against independent Hamilton equations."""
from math import pi, sqrt, sinh, cosh
import unittest
import numpy as np
from scipy.integrate import solve_ivp

from solver.axis_finite import initial_points, focus_point, cloud, asymptotics
from solver.material import sphere


class FiniteAxis(unittest.TestCase):
    def test_initial_spatial_exponential(self):
        labels = sphere().q0[::7]
        for ell in (1., 1.3):
            a, c = .04, 1/sqrt(.19)
            def hamilton(_, flat):
                x, mom = flat.reshape(2, -1, 3)
                D = 1+(x[:,:2]**2).sum(axis=1)
                v = np.column_stack([D[:,None]*mom[:,:2], mom[:,2]/(ell*ell*D)])
                dm = -(mom[:,:2]**2).sum(axis=1)+mom[:,2]**2/(ell*ell*D**2)
                return np.array([v, np.column_stack([x[:,:2]*dm[:,None],
                                                    np.zeros(len(x))])]).ravel()
            x = np.zeros_like(labels)
            x[:,0] = .9*c
            mom = a*labels[:,[0,2,1]]*np.array([1/c, 1/c, ell*c])
            sol = solve_ivp(hamilton, (0.,1.), np.array([x,mom]).ravel(),
                            method='DOP853', rtol=2e-13, atol=2e-15)
            self.assertTrue(sol.success)
            np.testing.assert_allclose(sol.y[:len(x)*3,-1].reshape(-1,3),
                                       initial_points(labels,a,ell=ell), atol=3e-13,rtol=0)

    def test_final_spacelike_connectors(self):
        # Reconstruct the full spacetime exponential with a separate canonical
        # Hamiltonian for each endpoint. No use of the Fermi root equation.
        for ell in (1.,1.3):
            T, ci, ui = pi/(2*ell), 1/sqrt(.19), .9/sqrt(.19)
            starts = initial_points(np.array([[1,1,1],[-1,1,-1],[0,-2,1],[0,0,1]]),.04,ell=ell)
            for start in starts:
                local, delta, pq, _ = focus_point(start,ell=ell)
                X,Y,Z = local
                state = [T,0.,0.,0.,ell*ui*X,ci*X,Z,ell*cosh(T)*Y]
                def rhs(_, v):
                    tau,p,q,phi,pt,pp,pq,py = v
                    D = 1+p*p+q*q
                    A = (-pt*pt+py*py/cosh(tau)**2)/(ell*ell)
                    force = -(pp*pp+pq*pq)+A/(D*D)
                    return [-pt/(ell*ell*D),D*pp,D*pq,py/(ell*ell*D*cosh(tau)**2),
                            py*py*sinh(tau)/(ell*ell*D*cosh(tau)**3),p*force,q*force,0.]
                sol=solve_ivp(rhs,(0.,1.),state,method='DOP853',rtol=2e-13,atol=1e-15)
                self.assertTrue(sol.success)
                np.testing.assert_allclose(sol.y[:4,-1],[T-delta,*pq,start[2]],atol=3e-13,rtol=0)

    def test_cubic_compact_residue(self):
        labels=sphere().q0
        coef=asymptotics(labels)
        last=None
        for a in (.01,.005,.001,.00001):
            f=cloud(labels,a)
            ratios=f['principal']/np.array([a,1.,a*a])
            np.testing.assert_allclose(ratios,coef,rtol=.002)
            if last is not None:
                self.assertLess(np.max(abs(ratios-coef)),last)
            last=np.max(abs(ratios-coef))
            Q=f['q']-f['q'].mean(axis=0)
            cov=Q.T@Q
            self.assertLess(np.max(abs(cov-np.diag(np.diag(cov)))),1e-14*a*a)
            self.assertTrue((f['singular']>0).all())
            self.assertLess(f['residual'],1e-14*a*a)
            np.testing.assert_allclose(f['q'][labels[:,1]==0],0.,atol=0)
