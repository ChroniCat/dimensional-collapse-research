"""Time of flight by wall-frame quadrature, independent of solve_ivp."""

from math import exp, expm1, hypot, log, sqrt

from scipy.integrate import quad


def plane_time(v, j, *, r=.05, width=1., x0=-8., px=1., py=0., detector=10.):
    """Finite right detector or first return to x-vt=x0 from a left incident state."""
    g = 1/sqrt(1-v*v)

    def radius(xi):
        return r + (1-r)/(1+exp(2*xi/width))

    Ri = radius(x0)
    E = hypot(1., px, py, j/Ri)
    K, q = g*(E-v*px), g*(px-v*E)
    if q <= 0 or x0 >= detector:
        raise ValueError("Need left incidence with a right detector")
    A = hypot(q, j/Ri)
    Rstar = abs(j)/A
    if Rstar <= r:
        def integrand(xi):
            return 1/sqrt(A*A-(j/radius(xi))**2)
        I = quad(integrand, x0, detector, epsabs=1e-10, epsrel=1e-11)[0]
        return g*g*(K*I+v*(detector-x0))

    # Set xi=xi_star-z² to remove the square-root endpoint singularity.
    h = (1-Rstar)/(Rstar-r)
    xi_star = width * log(h)/2
    if xi_star > detector:
        raise ValueError("A later turning point lies beyond this detector")

    def returning(z):
        # dr = R(xi_star-z²) - Rstar in cancellation-safe form
        delta = expm1(-2*z*z/width)
        dr = (1-Rstar)*(-delta)/(1+h*(1+delta))
        R = dr+Rstar
        return 2*z*R/(A*sqrt(dr*(R+Rstar)))

    I = quad(returning, 0, sqrt(xi_star-x0), epsabs=1e-10, epsrel=1e-11)[0]
    return 2*g*g*K*I
