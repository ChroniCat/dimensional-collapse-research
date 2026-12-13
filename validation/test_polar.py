"""Analytic and independent radial checks of the constrained polar calculation."""
import unittest
from math import exp, sqrt, log
import numpy as np
from scipy.integrate import quad, solve_ivp
from solver import polar, normal
from validation.polar_proof import bracket, exterior


class Polar(unittest.TestCase):
    def test_certificate(self):
        cells, pivots, Q, cap = exterior()
        self.assertEqual(cells, 29500)
        self.assertGreater(min(pivots), .45)
        self.assertLess(Q, -.25)

    def test_bracket(self):
        values, bounds, _ = bracket()
        self.assertLess(values[0], -124.)
        self.assertLess(values[1], -.08)
        self.assertGreater(min(bounds), .064)

    def test_vacuum(self):
        for k in range(1, 17):
            masses = np.linalg.eigvalsh(normal.vacuum(k, 1.))
            x = sqrt(1+k*k)
            expected = sorted([*masses, (x-2)**2-1, (x+2)**2-1])
            np.testing.assert_allclose(np.linalg.eigvalsh(polar.vacuum(k)), expected)
            self.assertEqual(masses[0] < -1, k <= 6)
            np.testing.assert_allclose(polar.system(20., k)[1], polar.vacuum(k), atol=1e-6)

    def test_trial_in_original_components(self):
        # Differentiate the trial prior to the Liouville change of variables.
        left, right = (.5*log(1e8*w/(1-w)-1) for w in (.3, .999))
        def form(q, i):
            g = polar.background(q)
            J = g['dq']
            h = 1e-5
            u = polar.trial(q)
            du = (polar.trial(q+h)-polar.trial(q-h))*J/(2*h)
            _, V, m, B = polar.system(q, 7)
            return [B@(du*du+u*(V@u)), B@(u*u)*m][i]*g['L']**2/J
        a, b = (quad(form, left, right, args=(i,), epsabs=1e-16)[0] for i in (0, 1))
        self.assertAlmostEqual(a, -2.89973335, places=7)
        self.assertAlmostEqual(a/b/1e9, -2.20951733, places=7)

    def test_intertwining(self):
        # Independent Taylor stencils in X, using a non-eigenfunction exp(tX).
        for q0 in (-1., 3., 9., 10.):
            for k in (7, 8):
                t = .63
                dt = .0007
                def rhs(x, q):
                    return [polar.background(q[0])['dq']]
                def value(i):
                    h = i*dt
                    q = q0 if i == 0 else solve_ivp(rhs, (0., h), [q0], rtol=1e-13,
                                                      atol=1e-14).y[0, -1]
                    g = polar.background(q)
                    a, p, w = g['up'], g['pp'], g['wp']
                    f = exp(t*h)
                    return np.array([k*(t-a), (t*t-2*a*t+k*k)/2, k*w, t])*f/g['r']**2, \
                        ((-t*t+2*p*t+k*k)/g['m']-2)*f
                F, z = map(np.array, zip(*(value(i) for i in (-2, -1, 0, 1, 2))))
                def jet(v):
                    return (v[2], (v[0]-8*v[1]+8*v[3]-v[4])/(12*dt),
                            (-v[0]+16*v[1]-30*v[2]+16*v[3]-v[4])/(12*dt**2))
                u, du, ddu = jet(F)
                z0, dz, ddz = jet(z)
                g = polar.background(q0)
                a, p, w = g['up'], g['pp'], g['wp']
                drift, V, m, B = polar.system(q0, k)
                np.testing.assert_allclose(B[:, None]*V, V.T*B)
                lhs = (-ddu-drift*du+V@u)/m
                rhs = np.array([k*(dz-a*z0), (ddz-2*a*dz+k*k*z0)/2, k*w*z0, dz])/g['r']**2
                np.testing.assert_allclose(lhs, rhs, rtol=2e-7)
                upp = -2*p*a-2*g['B']-g['A']*g['r']**2
                C = (ddu[1]+2*a*du[1]+(2*upp+k*k)*u[1]-2*k*(du[0]+a*u[0])
                     +2*k*w*u[2]-2*g['B']*du[3]-2*g['Bw']*w*u[3])
                self.assertAlmostEqual(2*C*g['r']**2/(g['m']*(-ddz+2*p*dz+k*k*z0)), 1.,
                                       places=6)

    def test_4d_einstein(self):
        # At tau=0 evaluate all components directly from first and second
        # coordinate derivatives of a four-dimensional metric in (X,xi,tau,phi).
        def ricci(g, dg, ddg):
            inv = np.linalg.inv(g)
            dinv = -inv@dg@inv
            def chi(d):
                return (d+d.swapaxes(0, 1)-d.transpose(1, 2, 0))/2
            ch = np.einsum('il,jkl->ijk', inv, chi(dg))
            dch = np.array([np.einsum('il,jkl->ijk', v, chi(dg))
                            +np.einsum('il,jkl->ijk', inv, chi(u))
                            for v, u in zip(dinv, ddg)])
            return (np.einsum('iijk->jk', dch)-np.einsum('jiki->jk', dch)
                    +np.einsum('iim,mjk->jk', ch, ch)-np.einsum('ijm,mik->jk', ch, ch))

        k, lam = 8, -7.5
        for q in (.1, 8., 9.9):
            g = polar.background(q)
            a, p, w = g['up'], g['pp'], g['wp']
            r, L, B, Bw = g['r'], g['L'], g['B'], g['Bw']
            ap = -2*p*a-2*B-r*r*g['A']
            pp = g['m']-2*p*p-r*r*g['A']
            wp = (r*r*g['Aw']+Bw)/2-2*p*w
            drift, V, m, _ = polar.system(q, k)
            U = np.array([.4, .1, -.3, .25])
            dU = np.array([0., -.2, .6, .13])
            def acc():
                return (V-lam*m*np.eye(4))@U-drift*dU
            def jet(jp):
                dU[1] = jp
                dU[0] = ((acc()[1]+2*a*dU[1]+(2*ap+k*k)*U[1]
                         -2*B*dU[3]-2*Bw*w*U[3])/(2*k)-a*U[0]+w*U[2])
                ddU = acc()
                psi = (dU[1]+2*a*U[1]-2*B*U[3])/k-U[0]
                psip = dU[0]+2*a*U[0]-k*U[1]-2*w*U[2]
                psipp = ddU[0]+2*a*dU[0]+2*ap*U[0]-k*dU[1]-2*w*dU[2]-2*wp*U[2]
                tr = (psipp+2*p*psip+((lam+2)*m-k*k)*psi
                      -2*(pp+2*p*p-2*a*p)*U[0]+(r*r*g['Aw']-4*p*w)*U[2])
                return tr,ddU,psi,psip,psipp
            t, t1 = jet(0.)[0], jet(1.)[0]
            _, ddU, psi, psip, psipp = jet(t/(t-t1))
            def metric(u, t):
                return 2*np.array([[u[0], 1j*u[1], 0, 0], [1j*u[1], -u[0], 0, 0],
                                   [0, 0, -t, 0], [0, 0, 0, t]])
            G = np.diag([r*r, r*r, -L*L, L*L])
            scale = np.diag([r*r, r*r, L*L, L*L])
            D = 2*np.diag([a, a, p, p])
            DD = 2*np.diag([ap, ap, pp, pp])+D@D
            H = scale@metric(U, psi)
            I = scale@metric(dU, psip)
            J = scale@metric(ddU, psipp)
            def pert(e):
                dg = np.zeros((4, 4, 4), complex)
                ddg = np.zeros((4, 4, 4, 4), complex)
                dg[0] = D@G+e*(D@H+I)
                dg[1], dg[2] = e*1j*k*H, e*.7*H
                ddg[0, 0] = DD@G+e*(DD@H+2*D@I+J)
                ddg[0, 1] = ddg[1, 0] = e*1j*k*(D@H+I)
                ddg[0, 2] = ddg[2, 0] = e*.7*(D@H+I)
                ddg[1, 1] = -e*k*k*H
                ddg[1, 2] = ddg[2, 1] = e*.7j*k*H
                ddg[2, 2] = -e*lam*H
                ddg[2, 2, 3, 3] += 2*(G[3, 3]+e*H[3, 3])
                dw = np.array([w, 0., 0., 0.])+e*np.array([dU[2], 1j*k*U[2], .7*U[2], 0.])
                da = np.array([0., 1., 0., 0.])+e*np.array([1j*dU[3], -k*U[3], .7j*U[3], 0.])
                return (ricci(G+e*H, dg, ddg)-2*np.outer(dw, dw)
                        -2*(B+e*Bw*U[2])*np.outer(da, da)
                        -(g['A']+e*g['Aw']*U[2])*(G+e*H))
            h = 1e-5
            residual = (pert(h)-pert(-h))/(2*h)
            self.assertLess(np.max(abs(residual)/(1+abs(G))), 1e-6)
