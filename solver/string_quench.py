"""Checks for the null-tachyon dimension-quenching construction.

The parent UHE10 -> HE9 solution is due to Hellerman and Swanson,
arXiv:0710.1628; no novelty is claimed for that solution. Here six untouched
spatial spectators are periodically identified, and the late-time weak-region
and oscillator statements are checked. M is a worldsheet mass, not a directly
identified laboratory target-space energy.
"""
from dataclasses import dataclass
from math import exp, log, pi, sqrt

import numpy as np
from scipy.special import jv, yv, jvp, yvp


@dataclass(frozen=True)
class Quench:
    alpha_prime: float = 1.
    beta: float = 1.
    mu: float = 1.
    phi0: float = log(1e-6)

    def __post_init__(self):
        if not all(np.isfinite(x) for x in (self.alpha_prime, self.beta, self.mu, self.phi0)):
            raise ValueError('Finite parameters required')
        if min(self.alpha_prime, self.beta, self.mu) <= 0:
            raise ValueError('alpha_prime, beta and mu must be positive')

    @property
    def q(self):
        return sqrt(2)/(self.alpha_prime*self.beta)

    def late_frame(self, xplus, xminus):
        B = self.beta*sqrt(self.alpha_prime)/2
        A = 1/B
        return A*xminus, B*xplus-A*xminus

    def inverse_frame(self, time, space):
        B = self.beta*sqrt(self.alpha_prime)/2
        return (time+space)/B, B*time

    def late_state(self, time, space):
        ell = sqrt(self.alpha_prime)
        logmass = log(self.mu)+2*(time+space)/ell
        phi = self.phi0+space/(2*ell)
        return dict(time=time, space=space, log_worldsheet_mass=logmass,
                    dilaton=phi, string_coupling=exp(phi),
                    # Width is the normalized unit oscillator ground-state RMS.
                    log_oscillator_width=-.5*(log(2)+logmass))

    def uniform_worldsheet_gate(self, space_min, mass_threshold):
        if mass_threshold <= 0:
            raise ValueError('Worldsheet mass threshold must be positive')
        return .5*sqrt(self.alpha_prime)*log(mass_threshold/self.mu)-space_min

    def central_charge(self):
        a, b, q = self.alpha_prime, self.beta, self.q
        gradient = np.array([b/4, -q/sqrt(2)])
        covariant = np.array([[a*b*b/4, -1.], [-1., 0.]])
        inverse = np.linalg.inv(covariant)
        norm = float(gradient @ inverse @ gradient)
        transfer = 6*a*norm
        return dict(dilaton_norm_squared=norm, central_charge_transfer=transfer,
                    left_initial=26., right_initial=15.,
                    left_final=26.-1.5+transfer, right_final=15.-1.5+transfer,
                    target_spatial_initial=9, target_spatial_final=8,
                    spectator_compact_dimensions=6,
                    large_spatial_initial=3, large_spatial_final=2)


def oscillator_mode(time, rate=1., mu=1., initial_y=1., initial_v=0.):
    """Exact k=0 solution of y''+mu^2 exp(2 rate t)y=0.

    time is worldsheet light-cone gauge time. It is distinct from the late
    target-space time in Quench.late_state. The Bessel equation supplies an
    independent reference for the ODE integration in validation.
    """
    if rate <= 0 or mu <= 0:
        raise ValueError('Positive rate and mu required')
    z0 = mu/rate
    basis = np.array([[jv(0, z0), yv(0, z0)],
                      [rate*z0*jvp(0, z0), rate*z0*yvp(0, z0)]])
    c = np.linalg.solve(basis, [initial_y, initial_v])
    t = np.asarray(time, dtype=float)
    z = z0*np.exp(rate*t)
    y = c[0]*jv(0, z)+c[1]*yv(0, z)
    velocity = rate*z*(c[0]*jvp(0, z)+c[1]*yvp(0, z))
    mass = mu*np.exp(rate*t)
    energy = .5*(velocity**2+mass**2*y**2)
    action = energy/mass
    asymptotic_action = rate*(c[0]**2+c[1]**2)/pi
    return dict(time=t, y=y, velocity=velocity, worldsheet_mass=mass,
                energy=energy, adiabatic_action=action,
                asymptotic_action=float(asymptotic_action),
                adiabatic_parameter=rate/mass)


def winding_bound(radii_in_string_units, winding):
    """Conservative alpha' M^2 lower bound for any nonzero winding sector.

    Rectangular ordinary periodic T6, B=0, no Wilson lines/spin twist. All
    oscillator weights are nonnegative. The four (E_L0,E_R0) vacuum pairs are
    (-15/16,-7/16), (1/16,-7/16), (1,0), (0,0). Their sums are at least
    -11/8. Averaging mass shells, dropping positive momentum and loosening
    -11/4 to -3 gives alpha'M^2 >= sum((w R/ls)^2)-3.
    This intentionally loose bound avoids using parent level matching for
    newly level-matched winding states. Zero winding uses the parent's
    tachyon-free physical spectrum instead; a negative bound is inconclusive.
    """
    r, w = np.asarray(radii_in_string_units, float), np.asarray(winding)
    if r.shape != (6,) or w.shape != (6,) or np.any(r <= 0) or not np.all(np.isfinite(r)):
        raise ValueError('Six finite positive radii and six winding integers required')
    if not np.all(np.isfinite(w)) or np.any(w != np.round(w)) or not np.any(w):
        raise ValueError('A nonzero integral winding vector is required')
    return float(np.sum((r*w)**2)-3.)
