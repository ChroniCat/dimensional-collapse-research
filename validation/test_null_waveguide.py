"""Independent Gaussian dynamics and the analytic all-future constants."""
from fractions import Fraction as F
from math import pi
import unittest

import numpy as np
from scipy.integrate import quad

from solver import null_waveguide as nw


class NullWaveguide(unittest.TestCase):
    def test_rational_coarse_constant(self):
        # Exact rational inequalities in the proof, not fitted sampled constants.
        c=2*F(25,741)+F(25,741)**2/F(100)+F(100,361)
        d=F(7,40)+F(580,741)**2/(4*(1-F(2,25)**2))
        self.assertLess(c,F(7,20))
        self.assertLess(F(58,741),F(2,25))
        self.assertLess(d,F(9,25))

    def test_exact_gaussian_norm_overlap_and_integral(self):
        for epsilon in (.1,.03,.01,.001):
            row=nw.out_gaussian(epsilon)
            zeta=complex(row['zeta_real'],row['zeta_imag'])
            C=complex(row['width_C_real'],row['width_C_imag'])
            def integrand(y):
                # Dimensionless y=sqrt(Omega)*Y.
                ground=np.exp(-y*y/2)/pi**.25
                out=zeta**(-.5)*np.exp(-C*y*y/2)/pi**.25
                return abs(out-ground)**2
            integral=quad(integrand,-10,10,epsabs=1e-15,epsrel=2e-11)[0]
            self.assertLess(abs(integral-row['state_distance']**2),2e-15)
            self.assertLess(abs(row['normalization']-1),2e-14)
            self.assertLessEqual(row['state_distance'],row['state_distance_bound'])
            self.assertLessEqual(row['state_distance_bound'],row['coarse_state_bound'])
        # Leading coefficient is a separate asymptotic diagnostic, not the bound.
        self.assertAlmostEqual(nw.out_gaussian(1e-5)['state_distance']/1e-5,3/16,places=8)

    def test_independent_fundamental_matrix_and_cauchy_evolution(self):
        for epsilon in (.1,.04,.01):
            for ratio in (1.1,2.):
                row=nw.cauchy_amplitude(epsilon,ratio)
                amplitude=complex(row['amplitude_real'],row['amplitude_imag'])
                independent=nw.bessel_amplitude(epsilon,ratio)
                refined=nw.bessel_amplitude(epsilon,ratio,phase_step=pi/24)
                self.assertLess(abs(independent-refined),1e-13)
                self.assertLess(abs(independent-amplitude),2e-10)
                self.assertLess(abs(row['final_norm']-1),2e-10)
                self.assertLess(row['amplitude_error'],row['endpoint_bound'])
                self.assertLess(row['leakage_probability'],row['coarse_endpoint_bound']**2)

    def test_zero_point_counterterm_is_phase_observable(self):
        for epsilon in (.1,.02,.005):
            row=nw.cauchy_amplitude(epsilon,1+2*pi*epsilon)
            self.assertLess(row['amplitude_error'],row['all_future_bound'])
            self.assertGreater(row['untuned_free_phase_error'],2-row['all_future_bound'])

    def test_band_threshold_and_all_future_bound(self):
        for tolerance in (.1,.01,.001):
            Omega=nw.onset_threshold(.7,2.3,tolerance)
            for ratio in (1.,3.,1000.):
                row=nw.propagator_bound(Omega,.7,2.3,ratio)
                self.assertLessEqual(row['all_future_bound'],tolerance*(1+2e-15))
                self.assertLessEqual(row['endpoint_bound'],row['coarse_endpoint_bound'])
                self.assertLessEqual(row['coarse_endpoint_bound'],row['all_future_bound'])
        for epsilon in (-1.,0.,.101,float('nan')):
            with self.assertRaises(ValueError):
                nw.state_bound(epsilon)

    def test_dirac_factorization_and_good_bad_components(self):
        sx=np.array([[0,1],[1,0]],dtype=complex)
        sy=np.array([[0,-1j],[1j,0]],dtype=complex)
        sz=np.diag([1.,-1.]).astype(complex)
        identity=np.eye(2)
        self.assertLess(np.linalg.norm(-1j*sy@sz-sx),1e-15)
        for a in (sx,sy,sz):
            self.assertLess(np.linalg.norm(a@a-identity),1e-15)
        for a,b in ((sx,sy),(sx,sz),(sy,sz)):
            self.assertLess(np.linalg.norm(a@b+b@a),1e-15)
        for Omega,beta,p,k in ((10.,1.,1.,.7),(40.,.5,2.,1.3),(100.,2.,.4,.2)):
            for y in (.4,1.):
                row=nw.dirac_lightfront_check(Omega,beta,p,k,y)
                refined=nw.dirac_lightfront_check(Omega,beta,p,k,y,step=5e-5)
                self.assertLess(row['first_order_relative_residual'],2e-8)
                self.assertLess(refined['first_order_relative_residual'],2e-8)
                self.assertLess(row['good_plus_spin_norm'],1e-15)
                # The constrained bad field need not have the same spin sector.
                self.assertGreater(row['bad_plus_spin_norm'],1e-7)


if __name__=='__main__':
    unittest.main()
