"""Auxiliary Ramond heavy-multiplet gap; no GSO or BRST claim.

One real boson Y and the two real chiral fermions form one massive Majorana
field. Circle length is 2*pi. All oscillator frequencies are worldsheet ones.
"""
from math import floor, hypot, isfinite, sqrt

from .lightcone_constraints import circle_vacuum_bound


def fermion_mode_bound(mass, rate, mode):
    """Analytic instantaneous negative-frequency amplitude of an out spinor.

    The second integration-by-parts bound requires k>=gamma. The local
    one-integration bound requires M/k>=1/sqrt(2) and J<2.
    """
    if not all(isfinite(x) and x > 0 for x in (mass, rate)):
        raise ValueError('Positive finite M and gamma required')
    k = abs(float(mode))
    if not isfinite(k):
        raise ValueError('Finite mode required')
    omega = hypot(mass, k)
    if k == 0:
        return dict(omega=mass, beta_bound=0., pair_excess_bound=0.,
                    q=0., J=0., local_bound=0., ultraviolet_bound=0.)
    q = rate*k*mass/(2*omega**3)
    J = rate*k*k/(12*omega**3)
    bounds = [1.]
    local = float('inf')
    uv = float('inf')
    if mass >= k/sqrt(2) and J < 2:
        local = q/(1-J/2)
        bounds.append(local)
    if k >= rate:
        uv = (rate*mass/4+rate*rate/8)/(k*k)
        bounds.append(uv)
    if k > rate/24:
        bounds.append((rate/(3*sqrt(3)*k))/(1-rate/(24*k)))
    bound = min(bounds)
    return dict(omega=omega, beta_bound=bound,
                pair_excess_bound=2*omega*bound*bound,
                q=q, J=J, local_bound=local, ultraviolet_bound=uv)


def fermion_circle_bound(mass, rate):
    """Full integer-mode Majorana excess; the Ramond zero mode contributes 0."""
    if not all(isfinite(x) and x > 0 for x in (mass, rate)):
        raise ValueError('Positive finite M and gamma required')
    if mass < max(1., 10*rate):
        raise ValueError('This all-mode certificate requires M>=max(1,10*gamma)')
    N = floor(mass)
    # Keep the transparent local formula for every finite term. The sharper
    # minimum in fermion_mode_bound is not needed for this table/certificate.
    finite = 0.
    for n in range(1, N+1):
        omega = hypot(mass, n)
        q = rate*n*mass/(2*omega**3)
        J = rate*n*n/(12*omega**3)
        finite += 2*omega*(q/(1-J/2))**2
    tail = sqrt(2)*(rate*mass/4+rate*rate/8)**2/N**2
    return dict(fermion_cutoff=N, fermion_zero_excess=0.,
                fermion_finite_D_bound=finite, fermion_tail_D_bound=tail,
                fermion_total_D_bound=finite+tail,
                fermion_uniform_D_bound=rate*rate)


def multiplet_bound(mass, rate):
    boson = circle_vacuum_bound(mass, rate)
    fermion = fermion_circle_bound(mass, rate)
    total = boson['total_D_bound']+fermion['fermion_total_D_bound']
    threshold = max(1., 10*rate, 82*rate*rate/5)
    return dict(worldsheet_M=mass, worldsheet_gamma=rate,
                boson_D_bound=boson['total_D_bound'], **fermion,
                multiplet_D_bound=total, multiplet_gap_bound=mass-2*total,
                relative_gap_bound=1-2*total/mass,
                uniform_half_gap_threshold=threshold)
