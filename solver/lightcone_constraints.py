"""Improved classical constraints and a bosonic-circle excitation bound.

These results do not assert a BRST mass gap for the complete heterotic string.
The circle has length 2*pi; M and gamma are worldsheet quantities.
"""
from math import ceil, exp, expm1, hypot, isfinite, sqrt

import numpy as np

from .worldsheet_quench_bounds import TAIL_CONSTANT, residual_integral


def spectral_derivative(values, order=1):
    values = np.asarray(values, dtype=float)
    modes = np.fft.fftfreq(len(values))*len(values)
    return np.fft.ifft((1j*modes)**order*np.fft.fft(values)).real


def densities(y, dy, mass):
    spatial = spectral_derivative(y)
    return .5*(dy*dy+spatial*spatial+mass*mass*y*y), dy*spatial


def reconstruct_longitudinal(h, j, a, beta):
    """Return oscillatory X^- and full d_tau X^- from improved constraints.

    X^+=a*tau, gamma=a*beta. The mean of X^- is an arbitrary integration
    constant, whereas its derivative is fixed. Level matching is necessary.
    Use an odd sampling size and enough samples for the product bandwidth.
    """
    h, j = np.asarray(h, dtype=float), np.asarray(j, dtype=float)
    if a <= 0 or beta <= 0 or h.shape != j.shape or h.ndim != 1:
        raise ValueError('Positive a,beta and matching one-dimensional arrays required')
    if len(h) % 2 == 0:
        raise ValueError('Use an odd sample count to avoid a Nyquist ambiguity')
    if abs(j.mean()) > 2e-11*max(1., float(np.max(np.abs(j)))):
        raise ValueError('The closed-string level-matching condition <j>=0 is required')
    n = np.fft.fftfreq(len(h))*len(h)
    H, J = np.fft.fft(h), np.fft.fft(j)
    gamma = a*beta
    U, D = np.zeros_like(H), np.zeros_like(H)
    nz = n != 0
    denominator = gamma*gamma+n[nz]*n[nz]
    U[nz] = beta*(H[nz]+gamma*J[nz]/(1j*n[nz]))/denominator
    D[nz] = beta*(gamma*H[nz]+1j*n[nz]*J[nz])/denominator
    D[0] = H[0]/a
    return np.fft.ifft(U).real, np.fft.ifft(D).real


def constraint_residual(y, dy, u, du, ddu, a, beta):
    """Direct T++ and T-- evaluation, independently of reconstruction."""
    ys = spectral_derivative(y)
    us, uss = spectral_derivative(u), spectral_derivative(u, 2)
    dus = spectral_derivative(du)
    plus = -a*(du+us)/2+(ddu+2*dus+uss)/(4*beta)+(dy+ys)**2/4
    minus = -a*(du-us)/2+(ddu-2*dus+uss)/(4*beta)+(dy-ys)**2/4
    return max(float(np.max(np.abs(plus))), float(np.max(np.abs(minus))))


def _F(u):
    v = u*u
    return v*(v-4)/(4*(1+v)**3)


F_EXTREMA = (sqrt(5-sqrt(21)), sqrt(5+sqrt(21)))
F_VARIATION_HALF = abs(_F(F_EXTREMA[0]))+abs(_F(F_EXTREMA[1]))


def mode_mixing_bound(mass, rate, mode):
    """Rigorous analytic |beta_inst,out| bound, with a summable UV tail.

    The integration-by-parts estimate retains cancellation of the free phase.
    q=Q/omega^2, r=omega_dot/(2*omega^2). The symbols beta and r in this
    function are oscillator coefficients, not the target tachyon exponent.
    """
    if not all(isfinite(x) and x > 0 for x in (mass, rate)):
        raise ValueError('Positive finite worldsheet M and gamma required')
    if int(mode) != mode:
        raise ValueError('Integer circle mode required')
    n = abs(int(mode))
    omega = hypot(mass, n)
    I = residual_integral(mass, rate, n)
    r = rate*mass*mass/(2*omega**3)
    if n:
        u = mass/n
        values = [_F(u)]
        values.extend(_F(x) for x in F_EXTREMA if x > u)
        values.append(0.)
        q_plus_variation = rate*rate/(n*n)*(abs(values[0])+sum(
            abs(right-left) for left, right in zip(values, values[1:])))
    else:
        # q=gamma^2/(4*M^2) decreases monotonically to zero.
        q_plus_variation = rate*rate/(2*mass*mass)
    direct = expm1(I)+r*exp(I)/2
    integrated = q_plus_variation/4+(expm1(I)-I)/2+r*exp(I)/2
    bound = min(direct, integrated)
    return dict(omega=omega, I=I, r=r, q_plus_variation=q_plus_variation,
                beta_bound=bound, vacuum_excess_bound=omega*bound*bound)


def circle_vacuum_bound(mass, rate, cutoff=None):
    """Finite sum plus analytic tail for D=<0_out|H-E_inst|0_out>.

    A real field has one n=0 oscillator and two real oscillators per n>0.
    The gap is for vectors orthogonal to its complete out vacuum only.
    """
    if not all(isfinite(x) and x > 0 for x in (mass, rate)):
        raise ValueError('Positive finite M and gamma required')
    N = max(1, ceil(mass), ceil(rate)) if cutoff is None else int(cutoff)
    if N < max(1, mass) or (cutoff is not None and N != cutoff):
        raise ValueError('Integer cutoff N>=max(1,M) required')
    finite = mode_mixing_bound(mass, rate, 0)['vacuum_excess_bound']
    finite += 2*sum(mode_mixing_bound(mass, rate, n)['vacuum_excess_bound']
                    for n in range(1, N+1))
    envelope = exp(TAIL_CONSTANT*rate/N)
    A = F_VARIATION_HALF/2+TAIL_CONSTANT**2*envelope/4
    B = envelope/4
    # sum_{n>N} n^-3 <= 1/(2*N^2); n^-5 <= 1/(4*N^4).
    tail = 2*sqrt(2)*A*A*rate**4/N**2+sqrt(2)*B*B*rate**2*mass**4/N**4
    D = finite+tail
    return dict(worldsheet_M=mass, worldsheet_gamma=rate, cutoff=N,
                finite_D_bound=finite, tail_D_bound=tail, total_D_bound=D,
                orthogonal_gap_bound=mass-2*D,
                relative_gap_bound=1-2*D/mass)


def uniform_half_gap_threshold(rate):
    """M above this threshold gives Q_out(H-E_out)Q_out >= (M/2)Q_out.

    The all-future certificate uses D<=31*gamma^2/10 and does not depend on
    floating-point evaluation of the sharper finite-sum bound.
    """
    if not isfinite(rate) or rate <= 0:
        raise ValueError('Positive finite gamma required')
    return max(1., 10*rate, 62*rate*rate/5)


def oscillator_coefficients(mode_value, mode_derivative, omega):
    """H=A(N_out+1/2)+(B a_out^2+B* a_out^dagger^2)/2."""
    A = abs(mode_derivative)**2+omega*omega*abs(mode_value)**2
    B = mode_derivative**2+omega*omega*mode_value**2
    return dict(A=A, B=B, all_spectrum_bottom=(omega-A)/2,
                orthogonal_gap_bound=2*omega-A,
                number_state_energy_increment=A)
