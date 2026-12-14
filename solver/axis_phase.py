"""Constrained static sector and presymplectic diagnostics on the regular axis.

The exact no-kernel proof is in validation.axis_phase_proof. The charge
formula below uses the bulk Iyer--Wald potential, with the R/2 normalization
of this repository. It does not assert a complete nonlinear phase space.
"""
from math import sqrt
import numpy as np


def geometry(X):
    x = 1/(1+np.exp(-2*X))
    h = 1/(1+np.exp(2*X))
    return x,h,x*h,np.sqrt(x*h/2)


def matrix(x):
    h,m = 1-x,x*(1-x)
    return np.array([[2,-h,-m,-1,m/2],
                     [0,0,0,x,0],
                     [0,0,0,0,x],
                     [4,-2*h,2*m,-2*(1+x),0],
                     [-4,0,8*h,-2,-4*h]])


def static_rhs(X, state):
    """d/dX of (chi,psi,V,P,W), P=psi'/x, W=V'/x."""
    x,_,_,_ = geometry(X)
    return matrix(x)@state


def lift(X, state):
    """Return the old six-state (chi,psi,V,chi',psi',V')."""
    prime = static_rhs(X,state)
    return np.r_[state[:3],prime[:3]]


def mixed_constraint(X, amplitudes, prime, harmonic):
    """Coefficient forced to zero by the nonconstant-Y mixed Einstein equation."""
    x,h,m,wp = geometry(X)
    a,c,J,psi,v,D = amplitudes
    return prime[1]+prime[3]-a+(1-2*x)*c+harmonic*J+2*wp*v


def charge_coefficients(X, amplitudes, prime, f, fp, generator_j, perturbation_j):
    """k_xi,phi=cosh(tau)*[A(Yg Yh,t-Yh Yg,t)+C Yh Yg,t].

    The omitted Fourier factor is exp(i*(generator_j+perturbation_j)*xi).
    The metric perturbation has no base/slice mixed components and uses
    delta g_AB=2*x[[a,iJ],[iJ,c]]Y and delta g_ij=2*psi*g_ij*Y.
    Both generator and perturbation may be complex Fourier representatives.
    C vanishes for a nonconstant slice harmonic satisfying the mixed equation.
    """
    x,h,m,wp = geometry(X)
    a,c,J,psi,v,D = amplitudes
    A = ((c+psi)*fp+generator_j*J*f)/h
    C = f*mixed_constraint(X,amplitudes,prime,perturbation_j)/h
    return np.array([A,C])


def relational(X, amplitudes, prime, harmonic, mixed=(0.,0.)):
    """Five local metric invariants using both background scalar fields.

    Valid for an embedding slice harmonic. mixed gives coefficients of
    delta g_Xi=K_X D_iY and delta g_xii=i*K_xi D_iY. The two matter
    perturbations first fix base coordinates; the slice trace then fixes
    the residual gradient diffeomorphism. Smooth Cartesian fields, rather
    than polar components individually, determine regularity at the axis.
    Boundary admissibility is a separate issue.
    """
    x,h,m,wp = geometry(X)
    a,c,J,psi,v,D = amplitudes
    ap,cp,Jp,pp,vp,Dp = prime
    t = v/wp
    tp = (vp-(1-2*x)*v)/wp
    q = psi-x*t
    qp = pp-2*m*t-x*tp
    return np.array([a-tp-h*t, c-h*t+harmonic*D,
                     J-(harmonic*t+Dp)/2,
                     mixed[0]-x*t+qp/h,
                     mixed[1]-x*D+harmonic*q/h])


def slow_pair_charge(X):
    """Surface Wronskian coefficient for conjugate j=+/-1 slow Lie modes."""
    x,h,m,wp = geometry(X)
    nu = sqrt(2)
    b = 2+nu
    f = np.exp(X)/(1+np.exp(2*X))**(b/2)
    y = 1-b*x
    coefficient = (-y*y+(2-m)*y+2*x-1)*f*f/(m*h)
    return dict(X=X,charge=coefficient,
                scaled=coefficient*np.exp((2*nu-2)*X),
                asymptote=-4*(1+nu))
