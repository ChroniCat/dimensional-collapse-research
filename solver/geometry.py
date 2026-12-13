"""At (t,x,y), each profile returns R, partial_t R, partial_x R, partial_y R."""

from dataclasses import dataclass
from math import exp, hypot, isfinite


def _check(r, width, *others):
    if not all(map(isfinite, (r, width, *others))) or not (0 < r < 1 and width > 0):
        raise ValueError("Require finite parameters, 0 < r < 1, width > 0")


def _fall(s, r, width):
    # Stable tanh tail even where tanh(s/width) rounds to 1.
    z = exp(-2 * abs(s) / width)
    a = z / (1 + z) if s >= 0 else 1 / (1 + z)
    return r + (1 - r) * a, -2 * (1 - r) * z / ((1 + z)**2 * width)


@dataclass(frozen=True)
class Uniform:
    r: float = 0.05
    width: float = 1.0
    midpoint: float = 8.0

    def __post_init__(self):
        _check(self.r, self.width, self.midpoint)

    def __call__(self, t, x, y):
        R, Rt = _fall(t - self.midpoint, self.r, self.width)
        return R, Rt, 0., 0.


@dataclass(frozen=True)
class Plane:
    v: float = 0.
    r: float = 0.05
    width: float = 1.0

    def __post_init__(self):
        _check(self.r, self.width, self.v)
        if abs(self.v) >= 1:
            raise ValueError("Require |v| < 1")

    def __call__(self, t, x, y):
        R, Rx = _fall(x - self.v * t, self.r, self.width)
        return R, -self.v * Rx, Rx, 0.


@dataclass(frozen=True)
class Disk:
    """Expanding disk of small R with an exactly constant core for t >= 0."""

    u: float = 0.6
    r: float = 0.05
    width: float = 1.0
    a: float = 6.0

    def __post_init__(self):
        _check(self.r, self.width, self.u, self.a)
        if not (0 < self.u < 1 and self.a > self.width):
            raise ValueError("Require 0 < u < 1 and a > width")

    def __call__(self, t, x, y):
        if t < 0:
            raise ValueError("Disk specified only for t >= 0")
        rho = hypot(x, y)
        z = 0.5 * (1 + (rho - self.a - self.u * t) / self.width)
        if z <= 0:
            return self.r, 0., 0., 0.
        if z >= 1:
            return 1., 0., 0., 0.
        R = self.r + (1-self.r) * z**3 * (10 + z * (-15 + 6*z))
        dr = 15 * (1-self.r) * (z * (1-z))**2 / self.width
        return R, -self.u * dr, dr * x / rho, dr * y / rho
