"""Smooth circle axis with a winding scalar, exact timelike orbits and probe spectrum."""
from math import pi, sin, cos, sqrt, tanh, cosh, sinh, asin, atan2, asinh
from scipy.special import eval_jacobi


def source(rho, scale=1.):
    """A negative rho is just a signed continuation of a radial chart."""
    if scale <= sqrt(.5):
        raise ValueError('Need a real, nonzero radial field')
    alpha = .5/scale**2
    kappa = sqrt(1-alpha)
    r = tanh(rho)
    h = 1/cosh(rho)**2
    return dict(L=scale*cosh(rho), r=r, w=kappa*asin(r), A=-2+2*alpha*h,
                B=r*r*(1-alpha*h), K=4*(2+((1+2*alpha)*h-1)**2+6*h*h))


def orbit(lam, ri=.9, speed=0., scale=1.):
    """First passage and rebound. speed is velocity in the local circle direction."""
    if not (0 < ri < 1 and 0 <= lam <= pi and scale > sqrt(.5)):
        raise ValueError('Check release radius, time or scale')
    ci = 1/sqrt(1-ri*ri)
    ui = ci*ri
    if abs(speed) >= min(ui, 1.):
        raise ValueError('The release point must be the outer turning point')
    j = ri*speed/sqrt(1-speed**2)
    omega = sqrt(1+j*j)
    if lam > pi/omega+1e-14:
        raise ValueError('Only the first return is tabulated')
    d = j/(ui*omega)
    # On the first return the unwrapped time reaches +pi/scale. Rounding
    # omega*lam just past pi would otherwise make atan2 jump to -pi.
    phase = min(pi, omega*lam)
    c, s = cos(phase), sin(phase)
    if abs(c) < 1.e-15:
        c = 0.
    a, b = ui*c, d*s
    u = sqrt(a*a+b*b)
    # Cartesian coordinates in the shrinking plane avoid a jump in angle.
    xi, eta = a*cos(j*lam)-b*sin(j*lam), a*sin(j*lam)+b*cos(j*lam)
    tau = atan2(sqrt(1+d*d)*s, ci*c)/scale
    return dict(proper=lam, tau=tau, j=j, omega=omega, xi=xi, eta=eta,
                rho=asinh(u), r=u/sqrt(1+u*u), rmin=abs(speed)/ci)


def beam(lam, ri=.9, scale=1.):
    """Position- and velocity-initialized Jacobi fields along zero-J geodesics."""
    tau = orbit(lam, ri, 0., scale)['tau']
    ci = 1/sqrt(1-ri*ri)
    x = 0. if abs(cos(lam)) < 1.e-15 else cos(lam)
    u = ri*ci*x
    c = sqrt(1+u*u)
    h = c**-2
    return dict(X=x, Y=c*cosh(tau)/ci, Z=ci*x/c,
                VX=sin(lam), VY=scale*c*sinh(tau),
                VZ=(sin(lam)+lam*(ci*ri)**2*x)/(ci*c),
                Kx=-1., Ky=-1+(1+1/scale**2)*ci**2*h*h,
                Kz=2*h-3*ci**2*h*h)


def probe(r, j=0, n=0, mass=0., scale=1.):
    """Regular Klein-Gordon radial mode, arbitrary real normalization."""
    if not (0 <= r <= 1 and isinstance(j, int) and isinstance(n, int) and n >= 0
            and mass >= 0 and scale > sqrt(.5)):
        raise ValueError('Invalid radial point or mode')
    m = abs(j)
    beta = sqrt(1+mass**2+m*m)
    mode = r**m*(1-r*r)**((1+beta)/2)*eval_jacobi(n, m, beta, 1-2*r*r)
    return scale**2*(1+m+beta+2*n)**2, float(mode)
