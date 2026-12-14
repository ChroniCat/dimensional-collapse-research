"""Independent original-equation and Noether-form checks for round eight."""
from fractions import Fraction
import unittest
from math import cosh,exp,pi,sinh,sqrt,tanh
import numpy as np
from scipy.integrate import solve_ivp

from solver import axis_phase as ph
from solver.axis_exceptional import constant_rhs,lie_amplitudes
from validation.axis_phase_proof import certificate
from validation.test_axis_exceptional import cauchy,equation_residual


def charge_from_jets(X,amplitudes,prime,f,fp,jg,jh,Yh=.7,th=.3,Yg=-.4,tg=.8,tau=0.):
    """Compute delta Komar - i_xi Theta from metric jets, without the formula."""
    x,h,m,wp = ph.geometry(X)
    G = np.diag([x,x,-1/h,cosh(tau)**2/h]).astype(complex)
    dg = np.zeros((4,4,4),complex)
    dg[0] = np.diag([2*m,2*m,-2*x/h,2*x*cosh(tau)**2/h])
    dg[2,3,3] = 2*cosh(tau)*sinh(tau)/h
    def perturb(a):
        ar,c,J,p,v,D = a
        return 2*np.array([[x*ar,1j*x*J,0,0],[1j*x*J,x*c,0,0],
                           [0,0,-p/h,0],[0,0,0,p*cosh(tau)**2/h]],complex)
    raw = perturb(amplitudes)
    H = raw*Yh
    dH = np.zeros_like(dg)
    dH[0] = (perturb(prime)+np.diag([2*h,2*h,2*x,2*x])@raw)*Yh
    dH[1],dH[2] = 1j*jh*H,raw*th
    dH[2,3,3] += 2*tanh(tau)*H[3,3]
    xi = np.array([-fp/m*Yg,-1j*jg*f/m*Yg,-f*tg,0],complex)
    dxi = np.zeros((4,4),complex)
    dxi[0,2],dxi[1,2],dxi[2,0] = -fp*tg,-1j*jg*f*tg,-fp/m*tg
    def connection(g,derivative):
        inverse = np.linalg.inv(g)
        out = np.zeros((4,4,4),complex)
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    out[a,b,c] = sum(inverse[a,l]*(derivative[b,c,l]+derivative[c,b,l]
                                                 -derivative[l,b,c])/2 for l in range(4))
        return inverse,out
    inverse,connection0 = connection(G,dg)
    def komar(e):
        g,derivative = G+e*H,dg+e*dH
        inv,ch = connection(g,derivative)
        cov = dxi+np.einsum('jil,l->ij',ch,xi)
        return np.sqrt(-np.linalg.det(g))/2*(inv[0]@cov[:,2]-inv[2]@cov[:,0])
    # Cauchy coefficient extraction avoids a hand-derived variation of Q.
    angle = 2*pi*np.arange(24)/24
    radius = .001
    deltaQ = sum(komar(radius*np.exp(1j*t))*np.exp(-1j*t) for t in angle)/(24*radius)
    raised = inverse@H@inverse
    draised = np.array([inverse@dH[k]@inverse-inverse@dg[k]@raised
                        -raised@dg[k]@inverse for k in range(4)])
    dtrace = np.array([np.trace(inverse@dH[k]-inverse@dg[k]@inverse@H)
                       for k in range(4)])
    divergence = np.array([sum(draised[n,a,n]+sum(connection0[a,n,l]*raised[l,n]
                            +connection0[n,n,l]*raised[a,l] for l in range(4))
                            for n in range(4)) for a in range(4)])
    theta = (divergence-inverse@dtrace)/2
    B = x*(1+x)/2
    theta -= 2*(inverse@np.array([wp,0,0,0]))*amplitudes[4]*Yh
    theta -= 2*B*(inverse@np.array([0,1,0,0]))*1j*amplitudes[5]*Yh
    contraction = np.sqrt(-np.linalg.det(G))*(xi[0]*theta[2]-xi[2]*theta[0])
    return deltaQ-contraction


class AxisPhase(unittest.TestCase):
    def test_reduction_recovers_original_constrained_system(self):
        for X in (-2.,.3,2.):
            z = np.array([.2,-.3,.4,.5,-.6])
            y = ph.lift(X,z)
            dz = ph.static_rhs(X,z)
            step = 1e-4
            # Differentiate the lifted path in the new five-state system.
            sol = solve_ivp(ph.static_rhs,(X,X+step),z,rtol=2e-13,atol=1e-14)
            sol2 = solve_ivp(ph.static_rhs,(X,X-step),z,rtol=2e-13,atol=1e-14)
            dy = (ph.lift(X+step,sol.y[:,-1])-ph.lift(X-step,sol2.y[:,-1]))/(2*step)
            np.testing.assert_allclose(dy,constant_rhs(X,y),rtol=2e-7,atol=2e-7)
            # The independent 4D jet check still sees all original equations.
            x,h,m,wp = ph.geometry(X)
            c,p,V,cp,pp,Vp = y
            second = constant_rhs(X,y)[3:]
            s = 1-2*x
            a = np.array([c,c,0,p,wp*V,0.])
            ap = np.array([cp,cp,0,pp,wp*(Vp+s*V),0.])
            app = np.array([second[0],second[0],0,second[1],
                            wp*(second[2]+2*s*Vp+(s*s-4*m)*V),0.])
            self.assertLess(max(abs(equation_residual(X,0,(a,ap,app)))),3e-6)

    def test_exact_connection_certificate(self):
        result = certificate(64)
        self.assertGreater(result['lower'],Fraction(-22254,1000))
        self.assertLess(result['upper'],Fraction(-22253,1000))
        self.assertLess(max(c['tail'] for c in result['columns']),Fraction(11,10**17))

    def test_frobenius_columns_against_different_ode(self):
        result = certificate(48)
        for col in result['columns'][:3]:
            initial = col['values'][0]
            # The existing six-state original system starts with its independent
            # fourth-order axis series, rather than this certificate's recurrence.
            from solver.axis_exceptional import constant_initial
            basis = [float(z.a) for z in initial[:3]]
            sol = solve_ivp(constant_rhs,(-8.,0.),constant_initial(-8.,basis),
                            rtol=2e-12,atol=1e-13,method='DOP853')
            old = sol.y[:,-1]
            direct = np.r_[old[:3],2*old[4:]]
            exact = np.array([float((a.interval()[0]+a.interval()[1])/2) for a in col['middle']])
            np.testing.assert_allclose(direct,exact,rtol=2e-10,atol=2e-10)

    def test_noether_surface_form_from_jets(self):
        a = np.array([.17,-.28,.31,.22,-.15,.09])
        ap = np.array([-.12,.18,-.23,.27,.19,-.05])
        for X in (-1.1,.2,1.3):
            for jg,jh in ((0,0),(1,-1),(2,3)):
                f,fp = .23,-.34
                A,C = ph.charge_coefficients(X,a,ap,f,fp,jg,jh)
                expected = A*((-.4)*.3-.7*.8)+C*.7*.8
                for tau in (-.7,0.,1.1):
                    direct = charge_from_jets(X,a,ap,f,fp,jg,jh,tau=tau)
                    self.assertLess(abs(direct-cosh(tau)*expected),
                                    2e-10*(1+cosh(tau)*abs(expected)))

    def test_mixed_equation_and_relational_invariants(self):
        for slow in (False,True):
            for X in (-2.,0.,2.):
                a,ap,app = cauchy(lambda z:lie_amplitudes(z,slow),X)
                self.assertLess(abs(ph.mixed_constraint(X,a,ap,int(slow))),3e-12)
                self.assertLess(max(abs(ph.relational(X,a,ap,int(slow)))),2e-10)
        # Arbitrary base and slice gauge jets, including nonzero mixed terms.
        for X in (-1.,.4,1.6):
            x,h,m,wp = ph.geometry(X)
            j,T,Tp,S,Sp,f,fp = 2,.7,-.3,.2,.4,-.6,.8
            a = np.array([Tp+h*T,h*T-j*S,(j*T+Sp)/2,x*T-f,wp*T,S])
            ap = np.zeros(6)
            ap[3],ap[4],ap[5] = 2*m*T+x*Tp-fp,wp*(Tp+(1-2*x)*T),Sp
            mixed = (x*T+fp/h,x*S+j*f/h)
            np.testing.assert_allclose(ph.relational(X,a,ap,j,mixed),0,atol=2e-14)

    def test_slow_lie_pair_has_zero_asymptotic_charge(self):
        nu = sqrt(2)
        for X in (2.,4.,6.,8.):
            a,ap,app = cauchy(lambda z:lie_amplitudes(z,True),X)
            # Complex conjugation changes the j,J,D signs together.
            a[[2,5]] *= -1
            ap[[2,5]] *= -1
            f = exp(X)/(1+exp(2*X))**((2+nu)/2)
            fp = (1-(2+nu)/(1+exp(-2*X)))*f
            A,C = ph.charge_coefficients(X,a,ap,f,fp,1,-1)
            reference = ph.slow_pair_charge(X)
            self.assertLess(abs(C),1e-9)
            self.assertAlmostEqual(A,reference['charge'],places=10)
        self.assertLess(abs(ph.slow_pair_charge(8)['scaled']+4*(1+nu)),2e-5)
        self.assertLess(abs(ph.slow_pair_charge(12)['charge']),.001)


if __name__ == '__main__':
    unittest.main()
