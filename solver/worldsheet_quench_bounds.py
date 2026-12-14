"""Uniform late-time bounds for a worldsheet oscillator, not a target propagator.

For omega^2=n^2+M^2 and M'=gamma*M, the future-normalized WKB remainder
has L1 control I<=gamma/(4*M). This bounds each mode's retarded kernel.
No Virasoro/BRST target-space energy conversion is supplied here.
"""
from math import asinh, ceil, exp, expm1, hypot, isfinite, log, pi, sin, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import hankel2, h2vp


TAIL_CONSTANT=(1+2/sqrt(5))/6


def residual_integral(mass,rate,mode):
    """Exact integral of |Q|/omega over the future, for the exponential profile."""
    n=abs(mode)
    if n==0:
        return rate/(4*mass)
    inverse=n/hypot(n,mass)
    if mass>=2*n:
        integral=inverse-5*inverse**3/3
    else:
        integral=4/(3*sqrt(5))+5*inverse**3/3-inverse
    return rate*integral/(4*n)


def circle_retarded_bound(mass_earlier,rate):
    """Uniform absolute kernel error on a 2*pi worldsheet circle; M_earlier>=1."""
    if mass_earlier<1 or rate<=0:
        raise ValueError('Require worldsheet M_earlier>=1 and gamma>0')
    N=ceil(mass_earlier)
    return rate*exp(rate/(2*mass_earlier))/(2*pi)*(
        1/(2*mass_earlier**2)+N/mass_earlier**2+4*TAIL_CONSTANT/N)


def data(mass, rate, mode):
    if not isfinite(mass) or not isfinite(rate) or mass <= 0 or rate <= 0:
        raise ValueError('Positive finite worldsheet mass and exponential rate required')
    if not isfinite(mode) or int(mode) != mode:
        raise ValueError('Integer worldsheet circle mode required')
    omega = hypot(mode, mass)
    fraction = (mass/omega)**2
    Q = rate*rate*(1.25*fraction*fraction-fraction)
    phase = (omega-abs(mode)*asinh(abs(mode)/mass))/rate
    I = rate/(4*mass)
    return dict(omega=omega, fraction=fraction, residual_Q=Q, phase=phase,
                I_bound=I, normalized_mode_error_bound=expm1(I),
                instantaneous_adiabatic=rate*fraction/omega)


def wkb(mass, rate, mode):
    row = data(mass, rate, mode)
    value = np.exp(-1j*row['phase'])/sqrt(2*row['omega'])
    derivative = (-rate*row['fraction']/2-1j*row['omega'])*value
    return complex(value), complex(derivative)


def exact_zero_mode(mass, rate):
    """Exact Hankel out mode with W[y,y*]=i, for n=0 only."""
    x = mass/rate
    coefficient = sqrt(pi)/(2*sqrt(rate))*np.exp(-1j*pi/4)
    return (complex(coefficient*hankel2(0,x)),
            complex(coefficient*rate*x*h2vp(0,x)))


def response(mass_initial, rate, mode, mass_ratio=1.7, rtol=3e-12, atol=3e-14):
    """Cauchy-ODE reference and theorem bound for one worldsheet retarded kernel."""
    if mass_ratio <= 1:
        raise ValueError('Final/initial worldsheet mass ratio must exceed one')
    first = data(mass_initial, rate, mode)
    last_mass = mass_initial*mass_ratio
    last = data(last_mass, rate, mode)
    interval = log(mass_ratio)/rate
    sol = solve_ivp(lambda t,y: [y[1], -(mode*mode+mass_initial**2*exp(2*rate*t))*y[0]],
                    (0.,interval), [0.,1.], method='DOP853',rtol=rtol,atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    normalization = sqrt(first['omega']*last['omega'])
    approximate = sin(last['phase']-first['phase'])/normalization
    bound = expm1(first['I_bound']+last['I_bound'])/normalization
    exact_numeric = float(sol.y[0,-1])
    error = abs(exact_numeric-approximate)
    return dict(worldsheet_gamma=rate, mode=mode, worldsheet_M_initial=mass_initial,
                worldsheet_M_final=last_mass, worldsheet_interval=interval,
                omega_initial=first['omega'],omega_final=last['omega'],
                phase_initial=first['phase'],phase_final=last['phase'],
                I_initial_bound=first['I_bound'],I_final_bound=last['I_bound'],
                retarded_ode=exact_numeric,retarded_wkb=approximate,
                absolute_error=error,error_bound=bound,error_bound_ratio=error/bound)
