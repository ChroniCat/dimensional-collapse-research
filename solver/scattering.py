"""Frame-aware analytics and event measurements for a monotone planar wall."""

from dataclasses import dataclass
from math import asinh, hypot, log, sqrt, tanh, ulp

from .dynamics import energy, evolve
from .geometry import Plane


@dataclass(frozen=True)
class Prediction:
    outcome: str
    critical_v: float
    margin: float
    turn_R: float | None = None
    turn_xi: float | None = None
    out_px: float | None = None
    out_E: float | None = None


def _constants(wall, initial):
    if not isinstance(wall, Plane):
        raise TypeError("The wall-frame invariant requires a Plane")
    R0 = wall(0, initial.x, initial.y)[0]
    M = hypot(1., initial.py, initial.j/R0)
    E = hypot(M, initial.px)
    g = 1/sqrt(1-wall.v**2)
    return R0, M, g, g*(E-wall.v*initial.px), g*(initial.px-wall.v*E)


def _barrier(j, left, right):
    # sqrt((j/right)^2 - (j/left)^2), avoiding 0 * infinity for j=0.
    s = right / left
    return abs(j)/right * sqrt(max(0., (1-s)*(1+s)))


def predict(wall, initial):
    """Right asymptotic momentum or reflected momentum back at the entry radius."""
    Ri, M, g, K, q = _constants(wall, initial)
    j, v = initial.j, wall.v
    B = _barrier(j, Ri, wall.r)
    vc = tanh(asinh(initial.px/M) - asinh(B/M))
    D = (q-B)*(q+B)
    if q <= 0:
        return Prediction("not_incident", vc, D)
    # Equality band accounts only for floating-point evaluation of the formula.
    if B and abs(q-B) <= 64*ulp(max(q, B, g*abs(initial.px))):
        return Prediction("critical", vc, D)
    if D < 0:
        R = abs(j)/hypot(q, j/Ri)
        if not wall.r < R < 1:
            return Prediction("unresolved", vc, D)
        xi = wall.width * log((1-R)/(R-wall.r))/2
        return Prediction("reflect", vc, D, R, xi, g*(-q+v*K), g*(K-v*q))
    return Prediction("transmit", vc, D, out_px=g*(sqrt(D)+v*K),
                      out_E=g*(K+v*sqrt(D)))


def detector_px(wall, initial, xi):
    """Exact outgoing positive-q branch at a finite right-hand detector."""
    Ri, _, g, K, q = _constants(wall, initial)
    R = wall(0, xi, 0)[0]
    q2 = q*q - _barrier(initial.j, Ri, R)**2
    if xi < initial.x or q <= 0 or q2 < 0:
        raise ValueError("Detector is not accessible on the incident branch")
    return g*(sqrt(q2)+wall.v*K)


def observe(wall, initial, *, duration=120., detector=None, **options):
    """Integrate until return or positive crossing. Finite timeouts stay unresolved.

    Classify the right detector only when remaining barrier and numerical
    safety margin are smaller than measured q². Keep the turning event.
    """
    v = wall.v
    detector = 10 * wall.width if detector is None else detector
    if detector <= initial.x:
        raise ValueError("Detector must be to the right of initial xi")
    if _constants(wall, initial)[-1] <= 0:
        return "not_incident", None

    def turn(t, z):
        return z[3] - v*energy(wall, initial.j, t, z)

    def returned(t, z):
        return z[0] - v*t - initial.x

    def crossed(t, z):
        return z[0] - v*t - detector

    turn.direction = returned.direction = -1
    crossed.direction = 1
    returned.terminal = crossed.terminal = True
    sol = evolve(wall, initial, duration, events=(turn, returned, crossed), **options)
    if len(sol.t_events[1]) and len(sol.t_events[0]):
        return "reflect", sol
    if len(sol.t_events[2]):
        t, z = sol.t[-1], sol.y[:, -1]
        E = energy(wall, initial.j, t, z)
        q2 = (z[3] - v*E)**2/(1-v**2)
        R = wall(t, z[0], z[1])[0]
        tail = _barrier(initial.j, R, wall.r)**2
        guard = 500*options.get("rtol", 1e-11)*E**2/(1-v**2)
        if q2 - tail > guard:
            return "transmit", sol
    return "unresolved", sol
