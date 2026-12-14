"""Mode-level checks of the analytic Volterra bound; no target-energy inference."""
from math import exp, expm1, hypot, log, pi, sqrt
import unittest

import numpy as np
from scipy.integrate import quad, solve_ivp

from solver import worldsheet_quench_bounds as wb


class WorldsheetQuenchBounds(unittest.TestCase):
    def test_residual_integral_and_uniform_mode_bound(self):
        for gamma in (.25,1.,3.):
            for M in (2*gamma,10*gamma):
                for n in (0,1,4,30,1000):
                    row=wb.data(M,gamma,n)
                    self.assertLessEqual(abs(row['residual_Q']),gamma*gamma/4*(1+1e-15))
                    # x=log(M(t)/M0) changes the infinite future into a
                    # rapidly decaying positive integral, evaluated independently.
                    value=quad(lambda x: abs(wb.data(M*exp(x),gamma,n)['residual_Q'])
                               /wb.data(M*exp(x),gamma,n)['omega']/gamma,
                               0,60,epsabs=1e-12,epsrel=1e-11)[0]
                    self.assertLessEqual(value,row['I_bound']*(1+1e-10))
                    analytic=wb.residual_integral(M,gamma,n)
                    self.assertLess(abs(value-analytic),3e-10)
                    if n:
                        self.assertLessEqual(analytic,wb.TAIL_CONSTANT*gamma/n*(1+2e-14))
                    self.assertLessEqual(row['instantaneous_adiabatic'],gamma/M*(1+1e-15))
        # Absolute Fourier-tail check. The missing tail is bounded analytically;
        # this does not sum a target-space BRST or p+ projection.
        M,gamma,terms=10.,1.,2000
        final=1.7*M
        error0=expm1(gamma/(4*M)+gamma/(4*final))/sqrt(M*final)
        series=error0
        for n in range(1,terms+1):
            I=wb.residual_integral(M,gamma,n)+wb.residual_integral(final,gamma,n)
            series+=2*expm1(I)/sqrt(hypot(M,n)*hypot(final,n))
        tail=2*wb.TAIL_CONSTANT*gamma*exp(gamma/(2*M))/(pi*terms)
        self.assertLess(series/(2*pi)+tail,wb.circle_retarded_bound(M,gamma))

    def test_exact_hankel_out_normalization_and_derivative(self):
        for gamma in (.3,1.,2.):
            for x in (3.,10.,40.,100.):
                M=gamma*x
                value,derivative=wb.exact_zero_mode(M,gamma)
                wronskian=value*derivative.conjugate()-derivative*value.conjugate()
                self.assertLess(abs(wronskian-1j),4e-14)
                row=wb.data(M,gamma,0)
                z=sqrt(2*row['omega'])*value
                zs=sqrt(2/row['omega'])*(derivative+gamma*value/2)
                free=np.exp(-1j*row['phase'])
                error=expm1(row['I_bound'])
                self.assertLessEqual(abs(z-free),error)
                self.assertLessEqual(abs(zs+1j*free),error)

    def test_retarded_bound_against_cauchy_ode_and_hankel_sign(self):
        for gamma in (.25,1.,3.):
            for n in (0,1,4,12):
                for x in (3.,10.,30.):
                    row=wb.response(gamma*x,gamma,n)
                    self.assertLess(row['absolute_error'],row['error_bound'])
                    if n==0:
                        first=wb.exact_zero_mode(gamma*x,gamma)[0]
                        last=wb.exact_zero_mode(1.7*gamma*x,gamma)[0]
                        green=-2*(last*first.conjugate()).imag
                        self.assertLess(abs(row['retarded_ode']-green),2e-11)
        # The retarded derivative has a positive unit jump, fixing its sign.
        M,gamma=4.,.7
        first=wb.exact_zero_mode(M,gamma)[0]
        last,derivative=wb.exact_zero_mode(M,gamma)
        self.assertLess(abs(-2*(last*first.conjugate()).imag),1e-15)
        self.assertLess(abs(-2*(derivative*first.conjugate()).imag-1),1e-14)

    def test_pplus_interval_uniformity_and_future_threshold(self):
        beta,alpha,mu,pmax,tolerance=.7,1.3,.2,3.,.01
        cutoff=log(beta*alpha*pmax/(4*mu*log(1+tolerance)))/beta
        for future in (cutoff,cutoff+1.,cutoff+4.):
            M=mu*exp(beta*future)
            uniform=expm1(beta*alpha*pmax/(4*M))
            self.assertLessEqual(uniform,tolerance*(1+2e-14))
            for pplus in (.01,.1,1.,pmax):
                for n in (0,1,100):
                    row=wb.data(M,beta*alpha*pplus,n)
                    self.assertLessEqual(row['normalized_mode_error_bound'],uniform*(1+1e-14))


if __name__=='__main__':
    unittest.main()
