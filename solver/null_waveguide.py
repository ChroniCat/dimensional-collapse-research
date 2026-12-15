"""A specified target scalar equation with an asymptotic 2+1 channel.

This is not the UHE10 BRST operator.  A four-dimensional Dirac mass
m(u,Y)=Omega(u)*Y induces the same minus-spin good-component equation;
its -Omega term comes from the mass gradient.  The background is prescribed
and the metric does not change rank.  The all-future theorem concerns a
positive light-front momentum band, not an unprojected retarded distribution.
"""
from math import asin, exp, expm1, isfinite, log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import hankel2e, jv, yv


def _positive(value, name):
    if not isfinite(value) or value <= 0:
        raise ValueError(f'{name} must be positive and finite')


def state_bound(epsilon):
    """Rigorous Volterra bound on ||chi_out-g_inst||, valid through eps=0.1."""
    _positive(epsilon, 'epsilon')
    if epsilon > .1:
        raise ValueError('The certified simple bound requires epsilon <= 0.1')
    delta = expm1(epsilon/4)
    eta = 2*delta/(1-delta)+epsilon/2
    kappa = delta+(1+delta)*eta/2
    a = ((1-delta)+1/(1-delta))/2
    b = eta*(1+delta)/2
    # a^2+b^2-1, evaluated without subtracting nearly equal numbers.
    a_minus_one = delta*delta/(2*(1-delta))
    excess = 2*a_minus_one+a_minus_one*a_minus_one+b*b
    squared = -2*expm1(-.25*np.log1p(excess))+.25*asin(kappa)**2
    return dict(epsilon=epsilon, volterra_delta=delta, width_error_bound=eta,
                phase_disk_radius=kappa, fidelity_lower=exp(-.5*np.log1p(excess)),
                state_distance_bound=sqrt(squared), coarse_state_bound=.6*epsilon)


def out_gaussian(epsilon):
    """Exact future Gaussian; z=Omega/(beta*p), with its physical phase fixed.

    chi=(Omega/pi)^(1/4) zeta^(-1/2) exp(-Omega*C*Y^2/2).
    Exponentially scaled Hankel functions avoid a large removable phase.
    """
    row = state_bound(epsilon)
    z = 1/epsilon
    h0, h1 = hankel2e(0,z), hankel2e(1,z)
    zeta = (sqrt(pi*z/2)*np.exp(-1j*pi/4)*h0).conjugate()
    C = 1j*(h1/h0).conjugate()
    overlap = (zeta*(1+C)/2)**(-.5)
    r, chirp = 1/C.real, -C.imag
    d = ((r-1)**2+chirp*chirp*r*r)/(4*r)
    root_fidelity = exp(-.25*np.log1p(d))
    distance_squared = (-2*expm1(-.25*np.log1p(d))
                        +4*root_fidelity*np.sin(np.angle(overlap)/2)**2)
    row.update(z=z, zeta_real=float(zeta.real), zeta_imag=float(zeta.imag),
               width_C_real=float(C.real), width_C_imag=float(C.imag),
               normalization=float(1/(abs(zeta)*sqrt(C.real))),
               overlap_real=float(overlap.real), overlap_imag=float(overlap.imag),
               fidelity=float(1/sqrt(1+d)),
               state_distance=sqrt(max(0.,distance_squared)),
               # The transverse H expectation divided by Omega/p.
               energy_over_Omega_over_p=float(abs(C-1)**2/(4*C.real)))
    return row


def propagator_bound(Omega_initial, beta, p_max, mass_ratio=1.):
    """Uniform compressed target evolution bound for every later endpoint."""
    for value, name in ((Omega_initial,'Omega_initial'),(beta,'beta'),(p_max,'p_max')):
        _positive(value,name)
    if not isfinite(mass_ratio) or mass_ratio < 1:
        raise ValueError('Omega_final/Omega_initial must be finite and >= 1')
    epsilon_initial = beta*p_max/Omega_initial
    first = state_bound(epsilon_initial)
    last = state_bound(epsilon_initial/mass_ratio)
    return dict(Omega_initial=Omega_initial, beta=beta, p_max=p_max,
                Omega_final=Omega_initial*mass_ratio,
                epsilon_initial=epsilon_initial,
                epsilon_final=epsilon_initial/mass_ratio,
                endpoint_bound=first['state_distance_bound']+last['state_distance_bound'],
                coarse_endpoint_bound=.6*epsilon_initial*(1+1/mass_ratio),
                all_future_bound=1.2*epsilon_initial)


def onset_threshold(beta,p_max,tolerance):
    """Sufficient Omega(u0) for permanent channel error <= tolerance."""
    for value,name in ((beta,'beta'),(p_max,'p_max'),(tolerance,'tolerance')):
        _positive(value,name)
    return beta*p_max*max(10.,1.2/tolerance)


def cauchy_amplitude(epsilon_initial, mass_ratio=2., rtol=3e-12, atol=3e-14):
    """Evolve an instantaneous ground by a Gaussian Riccati initial-value ODE.

    Returns <g0(u),U(u,u0)g0(u0)> after the transverse zero-point subtraction.
    The longitudinal free phase factors out exactly.
    """
    state_bound(epsilon_initial)
    if not isfinite(mass_ratio) or mass_ratio <= 1:
        raise ValueError('Omega_final/Omega_initial must exceed one')
    z_initial = 1/epsilon_initial
    interval = log(mass_ratio)

    def rhs(w,y):
        b,ell = y
        z = z_initial*exp(w)
        return (-b-1j*z*(b*b-1), -.25-.5j*z*(b-1))

    sol = solve_ivp(rhs,(0.,interval),[1+0j,0+0j],method='DOP853',
                    rtol=rtol,atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    b,ell = sol.y[:,-1]
    if b.real <= 0:
        raise RuntimeError('Gaussian lost a positive real width')
    amplitude = np.exp(ell)*np.sqrt(2/(1+b))
    untuned = amplitude*np.exp(-.5j*z_initial*(mass_ratio-1))
    bounds = propagator_bound(z_initial,1.,1.,mass_ratio)
    return dict(epsilon_initial=epsilon_initial,mass_ratio=mass_ratio,
                epsilon_final=epsilon_initial/mass_ratio,
                width_b_real=float(b.real),width_b_imag=float(b.imag),
                log_prefactor_real=float(ell.real),log_prefactor_imag=float(ell.imag),
                final_norm=float(abs(np.exp(ell))**2/sqrt(b.real)),
                amplitude_real=float(amplitude.real),amplitude_imag=float(amplitude.imag),
                amplitude_error=float(abs(amplitude-1)),
                leakage_probability=float(max(0.,1-abs(amplitude)**2)),
                endpoint_bound=bounds['endpoint_bound'],
                coarse_endpoint_bound=bounds['coarse_endpoint_bound'],
                all_future_bound=bounds['all_future_bound'],
                untuned_amplitude_real=float(untuned.real),
                untuned_amplitude_imag=float(untuned.imag),
                untuned_free_phase_error=float(abs(untuned-1)))


def bessel_amplitude(epsilon_initial,mass_ratio=2.,phase_step=pi/12):
    """Independent classical Bessel fundamental matrix / metaplectic reference.

    q(zi)=1, q_z(zi)=i fixes the initial Gaussian.  Unwrapping q's phase on
    an explicit fine grid fixes the metaplectic square-root branch.  This is
    a floating-point verification, not the proof of the operator bound.
    """
    state_bound(epsilon_initial)
    _positive(phase_step,'phase_step')
    if mass_ratio <= 1:
        raise ValueError('Omega_final/Omega_initial must exceed one')
    zi,zf = 1/epsilon_initial,mass_ratio/epsilon_initial
    matrix = np.array([[jv(0,zi),yv(0,zi)],[jv(1,zi),yv(1,zi)]])
    coeff = np.linalg.solve(matrix,np.array([1.,-1j]))
    grid = np.linspace(zi,zf,max(3,int(np.ceil((zf-zi)/phase_step))+1))
    q = coeff[0]*jv(0,grid)+coeff[1]*yv(0,grid)
    phase = np.unwrap(np.angle(q))[-1]
    b = 1j*(coeff[0]*jv(1,zf)+coeff[1]*yv(1,zf))/q[-1]
    ell = -.25*log(mass_ratio)-.5*log(abs(q[-1]))+.5j*(zf-zi-phase)
    return complex(np.exp(ell)*np.sqrt(2/(1+b)))


def dirac_lightfront_check(Omega=10.,beta=1.,p=1.,k=.7,scaled_y=.6,step=1e-4):
    """Independent first-order Dirac residual, rebuilding the bad component.

    D=k sigma1-i sigma2 dY+sigma3*m, m=Omega(u)*Y.
    The good field is eta_minus*chi; the bad field is D good/(sqrt(2)*p).
    Five-point derivatives check the original first-order equation instead
    of merely repeating the squared equation.  Results are dimensionless
    relative residuals, not interval error bounds.
    """
    for value,name in ((Omega,'Omega'),(beta,'beta'),(p,'p'),(step,'step')):
        _positive(value,name)
    state_bound(beta*p/Omega)
    sx=np.array([[0,1],[1,0]],dtype=complex)
    sy=np.array([[0,-1j],[1j,0]],dtype=complex)
    sz=np.diag([1.,-1.]).astype(complex)
    eta=np.array([1.,-1.],dtype=complex)/sqrt(2)
    Y=scaled_y/sqrt(Omega)

    def good(u,y):
        om=Omega*exp(beta*u)
        row=out_gaussian(beta*p/om)
        zeta=complex(row['zeta_real'],row['zeta_imag'])
        C=complex(row['width_C_real'],row['width_C_imag'])
        chi=(om/pi)**.25*zeta**(-.5)*np.exp(-om*C*y*y/2-1j*k*k*u/(2*p))
        return eta*chi, -om*C*y*eta*chi

    def bad(u,y):
        phi,dy=good(u,y)
        return (k*sx@phi-1j*sy@dy+sz@(Omega*exp(beta*u)*y*phi))/(sqrt(2)*p)

    # Use a central point slightly beyond the theorem boundary if eps=0.1.
    u=5*step/beta
    hu,hy=step/beta,step/sqrt(Omega*exp(beta*u))
    phi,_=good(u,Y)
    phi_u=(good(u-2*hu,Y)[0]-8*good(u-hu,Y)[0]
           +8*good(u+hu,Y)[0]-good(u+2*hu,Y)[0])/(12*hu)
    chi=bad(u,Y)
    chi_y=(bad(u,Y-2*hy)-8*bad(u,Y-hy)
           +8*bad(u,Y+hy)-bad(u,Y+2*hy))/(12*hy)
    Dchi=k*sx@chi-1j*sy@chi_y+sz@(Omega*exp(beta*u)*Y*chi)
    left=1j*sqrt(2)*phi_u
    residual=np.linalg.norm(left-Dchi)/max(np.linalg.norm(left),np.linalg.norm(Dchi),1.)
    plus_projector=(np.eye(2)+sx)/2
    return dict(Omega=Omega,beta=beta,p=p,k=k,scaled_y=scaled_y,
                difference_step=step,first_order_relative_residual=float(residual),
                good_plus_spin_norm=float(np.linalg.norm(plus_projector@phi)),
                bad_plus_spin_norm=float(np.linalg.norm(plus_projector@chi)),
                source_axis_energy_at_g1=Omega*Omega/2)
