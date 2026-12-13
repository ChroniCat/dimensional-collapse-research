"""M4A. Full Ricci contraction versus integrated optical squares on moving fronts."""

import argparse
from dataclasses import dataclass
from math import isfinite, log
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from experiments.run import write


@dataclass(frozen=True)
class Front:
    """Logs A=a*h, B=b*h, C=c*f, R=log(r)*f. Shear w=tilt*h."""

    v: float = -.6
    r: float = .05
    L: float = 1.
    a: float = 0.
    b: float = 0.
    c: float = 0.
    tilt: float = 0.
    shift: float = 0.  # W^theta_t = shift*h, zero in both exteriors

    def __post_init__(self):
        if (not all(map(isfinite, vars(self).values())) or not 0 < self.r <= 1
                or self.L <= 0 or abs(self.v) >= min(1., np.exp(self.a-self.b))):
            raise ValueError("Require L>0, 0<r<=1 and |v|<min(A/B)")

    def shape(self, s):
        if s.real <= -self.L:
            z = 0.
        elif s.real >= self.L:
            z = 1.
        else:
            z = (s/self.L+1)/2
        f = z**3*(10-15*z+6*z*z)
        h = 64*(z*(1-z))**3
        df = 15*(z*(1-z))**2/self.L
        dh = 96*(z*(1-z))**2*(1-2*z)/self.L
        return f, h, df, dh

    def profile(self, s):
        """Scales and s-derivatives at s=x-vt, including complex steps inside."""
        f, h, df, dh = self.shape(s)
        scales = np.exp([self.a*h, self.b*h, self.c*f, log(self.r)*f])
        ds = scales * [self.a*dh, self.b*dh, self.c*df, log(self.r)*df]
        return (*scales, self.tilt*h), (*ds, self.tilt*dh)

    def metric(self, s):
        (A, B, C, R, w), (dA, dB, dC, dR, dw) = self.profile(s)
        g = np.diag([-A*A, B*B, C*C, R*R+(w*C)**2])
        g[2, 3] = g[3, 2] = C*C*w
        gs = np.diag([-2*A*dA, 2*B*dB, 2*C*dC, 2*R*dR+2*w*C*(dw*C+w*dC)])
        gs[2, 3] = gs[3, 2] = C*C*dw + 2*C*dC*w
        if self.shift:
            # Replace dtheta with dtheta + W dt in the full metric.
            _, h, _, dh = self.shape(s)
            U = np.eye(4, dtype=g.dtype)
            dU = np.zeros_like(U)
            U[3, 0], dU[3, 0] = self.shift*h, self.shift*dh
            gs = dU.T@g@U + U.T@gs@U + U.T@g@dU
            g = U.T@g@U
        return g, gs

    def connection(self, s):
        g, gs = self.metric(s)
        dg = np.einsum("a,bc->abc", [-self.v, 1, 0, 0], gs)
        lower = (dg.transpose(1, 0, 2)+dg.transpose(1, 2, 0)-dg)/2
        return np.einsum("ad,dbc->abc", np.linalg.inv(g), lower)

    def ricci(self, s):
        # Gamma^a_bc and d_d Gamma^a_bc from the full 4-metric.
        G = self.connection(s)
        dGds = self.connection(s+1j*1e-20).imag/1e-20
        dG = np.einsum("d,abc->dabc", [-self.v, 1, 0, 0], dGds)
        return (np.einsum("aabc->bc", dG) - np.einsum("caba->bc", dG)
                + np.einsum("aad,dbc->bc", G, G) - np.einsum("acd,dba->bc", G, G))

    def ray(self, s, sign):
        """Future null tangent, normalized by dt/dlambda=1 in both plateaus."""
        (A, B, *_), _ = self.profile(s)
        dt = (1-sign*self.v)/(A*(A-sign*self.v*B))
        return np.array([dt, sign*A/B*dt, 0., -self.shift*self.shape(s)[1]*dt])


def integrals(front, sign=1, order=64):
    """Integrate along a complete ray. Both exterior regions have zero integrand."""
    if sign not in (1, -1):
        raise ValueError("Null direction must be +1 or -1")
    nodes, weights = np.polynomial.legendre.leggauss(order)
    direct = cost = length = 0.
    for s, ds in zip(front.L*nodes, front.L*weights):
        k = front.ray(s, sign)
        speed = abs(k[1]-front.v*k[0])
        length += ds/speed
        direct += (k @ front.ricci(s) @ k)*ds/speed
        # Independent optical expression. w' is a transverse shear contribution.
        (_, _, C, R, _), (_, _, dC, dR, dw) = front.profile(s)
        cost += speed*((dC/C)**2+(dR/R)**2+.5*(C/R*dw)**2)*ds
    bound = (front.c**2 + log(front.r)**2)/length
    return dict(affine_width=length, ricci_integral=direct, negative_square=-cost,
                abs_diff=abs(direct+cost), cost_lower_bound=bound)


def crossing(front, j=.1, px0=1., x0=-8., T=60.):
    """Classical particle with p_y=0. Track returns and exits in comoving s."""
    if front.shift:
        raise ValueError('The particle example requires W=0')
    if x0 >= -front.L:
        raise ValueError("Start in the left plateau")
    K = np.hypot(np.hypot(1., px0), j) - front.v*px0
    if px0/np.hypot(np.hypot(1., px0), j) <= front.v:
        raise ValueError("Need incidence from the left")

    def gap(s):
        (A, B, _, R, _), _ = front.profile(s)
        return K**2-(A**2-front.v**2*B**2)*(1+(j/R)**2)

    # The midpoint gap supplies a sufficient barrier witness for the examples.
    mid_gap = gap(0.)
    root = brentq(gap, -front.L, 0.) if mid_gap < 0 else None

    def local(s, px):
        (A, B, _, R, _), (dA, dB, _, dR, _) = front.profile(s)
        m = np.sqrt(1 + (j/R)**2 + (px/B)**2)
        speed = A*px/(B*B*m) - front.v
        force = -dA*m + (A/m)*(px*px*dB/B**3+j*j*dR/R**3)
        return speed, force, A*m-front.v*px

    def rhs(t, y):
        return local(*y)[:2]

    def turn(t, y):
        return local(*y)[0]

    def ret(t, y):
        return y[0]-x0

    def exit_right(t, y):
        return y[0]-front.L

    ret.direction = turn.direction = -1
    exit_right.direction = 1
    ret.terminal = exit_right.terminal = True
    sol = solve_ivp(rhs, (0, T), [x0, px0], method="DOP853", rtol=2e-12,
                    atol=2e-14, max_step=front.L/10, events=(turn, ret, exit_right))
    if not sol.success:
        raise RuntimeError(sol.message)
    turns, returns, exits = sol.y_events
    outcome = "reflect" if len(returns) else ("transmit" if len(exits) else "unresolved")
    return dict(j=j, gap_mid=mid_gap, gap_right=gap(front.L), observed=outcome,
                left_half_root=root, turn_s=turns[0, 0] if len(turns) else None,
                K_drift=max(abs(local(*z)[2]-K) for z in sol.y.T))


def cases():
    return {
        "flat_base": Front(),
        "static": Front(v=0.),
        "receding": Front(v=.6),
        "area_fixed": Front(c=-log(.05)),
        "curved_base": Front(a=.7, b=-.2),
        "curved_area_fixed": Front(a=.7, b=-.2, c=-log(.05)),
        "curved_shear": Front(a=.7, b=-.2, c=.25, tilt=.15),
        "mixed": Front(a=.7, b=-.2, c=.25, tilt=.15, shift=.45),
        "base_only": Front(a=.7, b=-.2, r=1.),
    }


def run(folder):
    folder.mkdir(parents=True, exist_ok=True)
    setups = cases()
    write(folder, "m4_null", (dict(case=name, sign=d, **vars(w), **integrals(w, d))
          for name, w in setups.items() for d in (1, -1)))
    write(folder, "m4_motion", (dict(case=name, **crossing(setups[name], j))
          for name in ("flat_base", "curved_base") for j in (0., .1)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    run(parser.parse_args().output)
