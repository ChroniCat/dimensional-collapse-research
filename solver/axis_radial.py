"""Full radial local-zeta stress of the original minimal scalar (round eight).

The original, noncompact four-dimensional operator is NOT assigned the
auxiliary discrete eigenvalues. Its Friedrichs Green kernel is conformally
conjugate to that of a singular operator on S2(1) x S2(1/2). Explicit local
Hadamard differences convert the latter's finite parts to the ORIGINAL zeta
prescription. See theory/M3-axis-radial.md for the derivation and IR argument.

All quantities have external curvature length one. The stress is a test-field
one-loop result, not a solution of the coupled semiclassical source equations.
Numerical controls are convergence evidence, not certified error intervals.
"""
from functools import lru_cache
from math import atanh, ceil, cosh, isfinite, log, pi, sqrt, tanh

import numpy as np
from scipy.special import betaln, eval_jacobi, exp1, gammaln, kv

from solver.axis import orbit

DEN = 16*pi*pi
# cutoff/h, polynomial degree, spectral tail, angular summation method.
# The high-eigenvalue sphere expansion is independently compared to direct sums.
CONFIGURATIONS = ((.002, 4, 48., 'em'), (.0015, 4, 48., 'em'),
                  (.003, 4, 48., 'em'), (.002, 5, 48., 'em'),
                  (.002, 4, 64., 'em'), (.002, 4, 48., 'exact'))
_SPHERE = np.array([1, 1/3, 1/15, 4/315, 1/315, 4/3465,
                    382/675675, 232/675675, 2833/11486475,
                    560204/2749862115, 13051226/68746552875,
                    311192456/1581170716125, 1064987954/4743512148375],
                   dtype=np.longdouble)


def _check_coupling(coupling):
    if not isfinite(coupling) or not 0 <= coupling <= 1/6:
        raise ValueError('Require massless scalar with 0<=curvature coupling<=1/6')


def coefficients(rho, coupling=0.):
    """Geometric heat coefficients and local finite-part conversion, mu=1.

    A is one unit sphere direction; B radial; C the shrinking-circle direction.
    The values at rho=0 are limits in a regular Cartesian transverse frame.
    """
    _check_coupling(coupling)
    if not isfinite(rho) or not 0 <= rho <= 4:
        raise ValueError('Use 0<=rho<=4; the exterior endpoint has its own formula')
    h, r, z = 1/cosh(rho)**2, tanh(rho), coupling
    x, b = r*r, 1-6*z
    R = 4*h-6
    Ric = np.array([h-2, 2*h-2, 0.])
    HessR = np.array([-8*x*h, 16*h-24*h*h, -8*h*h])
    LapRic = np.array([2*h-6*h*h, -4*h, -4*h*h])
    RiemI = np.array([4-8*h+10*h*h, 4+8*h*h, 12*h*h])
    RicR = np.array([4-7*h+2*h*h, 4-2*h, 2*h*h])
    a1 = b*(-1+2*h/3)
    a2 = .5*(1/6-z)**2*R*R+h*h*(-31/90+8*z/3)
    M = ((z-1/6)*R*Ric/6+(1/30-z/6)*HessR-LapRic/60
         +Ric*Ric/45-RiemI/90-RicR/90)
    c2 = a2/2+M
    Qbar = 1+4*z+b/h
    a1bar = 5/3-Qbar
    a2bar = 71/45-5*Qbar/3+Qbar*Qbar/2-2*b/(3*h*h)
    Mbar = np.array([Qbar/6-13/45,
                     2*Qbar/3-58/45-b*(6-4*h)/(6*h*h),
                     2*Qbar/3-58/45-2*b*(2*h-1)/(6*h*h)])
    c2bar = a2bar/2+Mbar
    c0 = ((1+h)/6-a1*log(h)/2)/(8*pi*pi)
    a1h = 2*b/3
    c0h = (1/6-a1h*log(h)/2-a1/(2*h))/(8*pi*pi)
    c0hh = (-a1h/h+a1/(2*h*h))/(8*pi*pi)
    c0p = -2*r*h*c0h
    c0pp = (4*h-6*h*h)*c0h+4*x*h*h*c0hh
    a1p = -2*r*h*a1h
    a1pp = a1h*(4*h-6*h*h)
    V2rad = -a1pp/16+M[1]/4+a2/8
    V2A = (M[0]/4+a2/8)/h
    c2rad = ((24*h*h+8*h-11)/360+V2rad*log(h)
             -a1*(1-2*h)/24)/(8*pi*pi)
    c2A = ((4*h*h+3*h-11)/(360*h)+V2A*log(h)
           -a1*x/(24*h))/(8*pi*pi)
    return dict(rho=rho, coupling=z, h=h, r=r, b=b, R=R, Ric=Ric,
                a1=a1, a1p=a1p, a1pp=a1pp, a2=a2, M=M, c2=c2,
                Qbar=Qbar, a1bar=a1bar, a2bar=a2bar, c2bar=c2bar,
                c0=c0, c0p=c0p, c0pp=c0pp, c2rad=c2rad, c2A=c2A)


def radial_mode(r, n, j, coupling=0.):
    """Normalized auxiliary Jacobi mode, integral_0^1 r*u(r)^2 dr = 1."""
    _check_coupling(coupling)
    if not 0 <= r < 1 or not isinstance(n, int) or n < 0 or not isinstance(j, int):
        raise ValueError('Use 0<=r<1, integer n>=0 and integer j')
    a, v = abs(j), sqrt(j*j+1-6*coupling)
    ln = (log(2*(2*n+a+v+1))+gammaln(n+1)+gammaln(n+a+v+1)
          -gammaln(n+a+1)-gammaln(n+v+1))
    u = np.exp(ln/2)*r**a*(1-r*r)**(v/2)*eval_jacobi(n, a, v, 1-2*r*r)
    return dict(value=float(u), eigenvalue=(1+a+v+2*n)**2+4*coupling, nu=v)


@lru_cache(maxsize=2)
def _modes(lower, coupling, tail):
    top = sqrt(tail/lower-4*coupling)
    rows = []
    for j in range(ceil(top/2)+1):
        v = sqrt(j*j+1-6*coupling)
        for n in range(max(0, int((top-1-j-v)//2)+1)):
            rows.append((n, j, v, (1+j+v+2*n)**2+4*coupling, 1 if j == 0 else 2))
    return np.array(rows).T


def sphere_weights(t, eigenvalues, method='em', tail=48.):
    """Integrated S2 heat sums, independently testable against direct l sums.

    Return sum_l (2l+1) exp[-t(L_l+M)]/(L_l+M), and the same with L_l/2.
    For M>=90, the default integrates the sphere heat expansion through t^11;
    the exact method keeps the angular sum. Neither includes 1/(4*pi).
    """
    if method not in ('em', 'exact') or t <= 0:
        raise ValueError('Positive cutoff and em/exact angular method required')
    E = np.asarray(eigenvalues, dtype=np.longdouble)
    W0 = np.zeros(len(E), dtype=np.longdouble)
    WA = W0.copy()
    small = E < 90 if method == 'em' else np.ones(len(E), bool)
    l = np.arange(ceil(sqrt(tail/t))+2, dtype=np.longdouble)
    LL, count = l*(l+1), 2*l+1
    ids = np.flatnonzero(small)
    for first in range(0, len(ids), 128):
        ix = ids[first:first+128]
        den = LL[:, None]+E[None, ix]
        value = np.exp(-t*den)/den
        W0[ix] = count@value
        WA[ix] = (count*LL/2)@value
    high = E[~small]
    if len(high):
        ze = high*t
        ex = np.exp(-ze)
        e1 = exp1(np.array(ze, dtype=float)).astype(np.longdouble)
        s0 = e1+_SPHERE[1]*ex/high
        sa = (ex/t-high*e1)/2
        integral = ex/high
        for k in range(2, len(_SPHERE)):
            sa -= (k-1)*_SPHERE[k]*integral/2
            integral = ex*t**(k-1)/high+(k-1)*integral/high
            s0 += _SPHERE[k]*integral
        W0[~small], WA[~small] = s0, sa
    return np.array([W0, WA])


def _profiles(rho, coupling, lower, tail):
    """Stable normalized Jacobi recurrence, including two rho derivatives."""
    n, j, nu, eigenvalues, deg = _modes(lower, coupling, tail)
    h, r = 1/cosh(rho)**2, tanh(rho)
    x, Z = r*r, 1-2*r*r
    Zp, Zpp = -4*r*h, -4*h*(3*h-2)
    u = np.zeros((3, len(eigenvalues)), dtype=np.longdouble)
    groups = np.r_[0, np.flatnonzero(np.diff(j))+1, len(j)]
    for start, end in zip(groups[:-1], groups[1:]):
        a, v = j[start], nu[start]
        logN0 = (log(2)-betaln(a+1, v+1))/2
        if rho:
            value = np.exp(np.longdouble(logN0+a*log(r)+v*log(h)/2))
            deriv = a*h/r-v*r
            second = -(2*a+v)*h-a*h*h/x
            current = np.array([value, deriv*value, (deriv**2+second)*value],
                               dtype=np.longdouble)
        else:
            norm = np.exp(np.longdouble(logN0))
            current = np.array([norm if a == 0 else 0., norm if a == 1 else 0.,
                                -v*norm if a == 0 else 2*norm if a == 2 else 0.],
                               dtype=np.longdouble)
        before = np.zeros(3, dtype=np.longdouble)
        previous = 0.
        for k, ix in enumerate(range(start, end)):
            u[:, ix] = current
            den = 2*k+a+v
            middle = ((v-a)/(a+v+2) if k == 0
                      else (v*v-a*a)/(den*(den+2)))
            upper = 2/(den+2)*sqrt((k+1)*(k+a+1)*(k+v+1)*(k+a+v+1)
                                  /((den+1)*(den+3)))
            nxt = ((Z-middle)*current-previous*before)/upper
            nxt[1] += Zp*current[0]/upper
            nxt[2] += (2*Zp*current[1]+Zpp*current[0])/upper
            before, current, previous = current, nxt, upper
    return np.array([u[0]**2, 2*u[0]*u[1], 2*(u[1]**2+u[0]*u[2]), u[1]**2/h])


@lru_cache(maxsize=256)
def samples(rho, coupling=0., configuration=0):
    """Raw and exactly subtracted auxiliary finite-cutoff quantities.

    Columns are Fbar, d_rho Fbar, d_rho^2 Fbar, DAbar, DBbar. A caller can
    refit these saved numbers without invoking the finite-part routine.
    """
    c = coefficients(rho, coupling)
    if rho > 3.1:
        raise ValueError('Numerics validated through rho=3.1; use asymptotic for r=1')
    if not isinstance(configuration, int) or not 0 <= configuration < len(CONFIGURATIONS):
        raise ValueError('Unknown convergence configuration')
    physical, degree, tail, method = CONFIGURATIONS[configuration]
    lower = physical*c['h']
    times = np.linspace(lower, 7*lower, 13)
    profile = _profiles(rho, coupling, lower, tail)
    eigenvalues, deg = _modes(lower, coupling, tail)[3:]
    raw, values = [], []
    ap = -2*c['b']*c['r']/c['h']
    app = 2*c['b']-4*c['b']/c['h']
    for t in times:
        w0, wa = sphere_weights(float(t), eigenvalues, method, tail)*deg/(8*pi*pi)
        numbers = np.array([profile[0]@w0, profile[1]@w0, profile[2]@w0,
                            profile[0]@wa, profile[3]@w0])
        t = np.longdouble(t)
        logarithm = np.log(t)+np.euler_gamma
        counter = np.array([1/t-c['a1bar']*logarithm, -ap*logarithm,
                            -app*logarithm,
                            .25/t**2+(c['a1bar']/2-1/6)/t-c['c2bar'][0]*logarithm,
                            .25/t**2+(c['a1bar']/2-2/3)/t-c['c2bar'][1]*logarithm],
                           dtype=np.longdouble)/DEN
        raw.append(np.array(numbers, dtype=float))
        values.append(np.array(numbers-counter, dtype=float))
    return times, np.array(values), np.array(raw), profile.shape[1]


@lru_cache(maxsize=256)
def finite_parts(rho, coupling=0., configuration=0):
    """Original-metric F and three derivative finite parts, in the mu=1 scheme."""
    c = coefficients(rho, coupling)
    times, values, raw, count = samples(rho, coupling, configuration)
    physical, degree, tail, method = CONFIGURATIONS[configuration]
    poly = np.polynomial.polynomial.polyfit(times/times[-1], values, degree)
    F, Fp, Fpp, DA, DB = poly[0]
    h, r, z = c['h'], c['r'], coupling
    Fg = h*F+c['c0']
    Fgp = h*Fp-2*r*h*F+c['c0p']
    Fgpp = h*Fpp-4*r*h*Fp+(4*h-6*h*h)*F+c['c0pp']
    lap = Fgpp+(2*r+h/r)*Fgp if rho else 2*Fgpp
    common = (h*h*c['a2bar']-c['a2'])/(32*pi*pi)
    DAg = h*h*DA+common-2*h*c['c2A']
    DBg = h*h*DB-h*r*Fp+h*r*r*F+common+c['c0pp']/4-2*c['c2rad']
    # Field equation, including the local-zeta(0) finite term. This is not
    # an independent test of the trace identity; conservation is tested separately.
    DCg = lap/2-z*c['R']*Fg+c['a2']/DEN-2*DAg-DBg
    fitted = np.polynomial.polynomial.polyval(times/times[-1], poly).T
    return dict(rho=rho, coupling=coupling, configuration=configuration,
                lower=times[0], upper=times[-1], degree=degree, tail=tail,
                angular_direct=int(method == 'exact'), modes=count,
                wick=Fg, wick_prime=Fgp, wick_second=Fgpp, lap_wick=lap,
                DA=DAg, DB=DBg, DC=DCg, Fbar=F, Fbar_prime=Fp,
                Fbar_second=Fpp, DAbar=DA, DBbar=DB,
                fit_residual=float(np.max(abs(values-fitted))))


def stress(r, coupling=0., mu=1., configuration=0):
    """Mixed tensor diag(A,A,B,C) and static energy -A; r=1 uses the exterior-limit formula."""
    _check_coupling(coupling)
    if not isfinite(r) or not 0 <= r <= 1 or not isfinite(mu) or mu <= 0:
        raise ValueError('Require 0<=r<=1 and mu>0')
    if r == 1:
        return asymptotic(coupling, mu)
    rho = atanh(r)
    c, p = coefficients(rho, coupling), finite_parts(rho, coupling, configuration)
    z, h = coupling, c['h']
    shift = 2*log(mu)/DEN
    F = p['wick']+shift*c['a1']
    Fp = p['wick_prime']+shift*c['a1p']
    Fpp = p['wick_second']+shift*c['a1pp']
    lap = Fpp+(2*r+h/r)*Fp if r else 2*Fpp
    D = np.array([p['DA'], p['DB'], p['DC']])+shift*c['c2']
    hess = np.array([r*Fp, Fpp, h/r*Fp if r else Fpp])
    A, B, C = D+(z-.25)*lap-z*hess+z*c['Ric']*F
    return dict(r=r, rho=rho, h=h, coupling=z, mu=mu, wick=F,
                wick_prime=Fp, wick_second=Fpp, DA=D[0], DB=D[1], DC=D[2],
                lap_wick=lap, local_zeta0=c['a2']/DEN, energy=-A,
                azimuthal=A, radial=B, circle=C, trace=2*A+B+C,
                fit_residual=p['fit_residual'])


def asymptotic(coupling=0., mu=1., winding_terms=12):
    """Analytic pointed H3(1) x S1(1) limit, including all UV finite terms.

    The massive Bessel series is exponentially convergent for b>0. At b=0
    its sum is evaluated analytically. The default 12 terms is ample for the
    original b=1 field; near b=0 use more terms or the conformal endpoint.
    """
    _check_coupling(coupling)
    if not isfinite(mu) or mu <= 0 or not isinstance(winding_terms, int) or winding_terms < 1:
        raise ValueError('Positive mu and positive integer winding count required')
    b = 1-6*coupling
    if b == 0:
        F, A, C = 1/(48*pi*pi), 1/(1440*pi*pi), -1/(480*pi*pi)
    else:
        q = np.arange(1, winding_terms+1, dtype=float)
        argument = 2*pi*q*sqrt(b)
        topF = np.sum(sqrt(b)*kv(1, argument)/(4*pi**3*q))
        topA = np.sum(b*kv(2, argument)/(8*pi**4*q*q)
                      +b**1.5*kv(1, argument)/(12*pi**3*q))
        logarithm = log(b/mu**2)
        F = b*(logarithm-1)/(16*pi*pi)+topF
        A = b*b*(logarithm+.5)/(192*pi*pi)+topA
        C = b*b*(1.5-logarithm)/(64*pi*pi)-3*topA
    # On the homogeneous endpoint, derivatives of F vanish identically.
    ric = -2.
    DA = A-coupling*ric*F
    return dict(r=1., rho=float('inf'), h=0., coupling=coupling, mu=mu,
                wick=float(F), wick_prime=0., wick_second=0.,
                DA=float(DA), DB=float(DA), DC=float(C), lap_wick=0.,
                local_zeta0=b*b/(32*pi*pi), energy=float(-A),
                azimuthal=float(A), radial=float(A), circle=float(C),
                trace=float(3*A+C), fit_residual=0.)


def falling_stress(proper, ri=.9, coupling=0., mu=1., configuration=0):
    """Same zero-circle-momentum orbit as the other round-eight tracks."""
    path = orbit(proper, ri)
    # Roundoff-equivalent points on the outgoing leg share expensive mode sums.
    radius = round(path['r'], 14)
    row = stress(radius, coupling, mu, configuration)
    gamma2 = row['h']/(1-ri*ri)
    s2 = max(0., gamma2-1.)
    gap = row['radial']-row['azimuthal']
    return dict(proper=proper, r=radius, coupling=coupling, mu=mu,
                gamma=sqrt(gamma2), static_energy=row['energy'],
                energy=row['energy']+s2*gap, radial=row['radial']+s2*gap,
                azimuthal=row['azimuthal'], circle=row['circle'],
                flux_magnitude=sqrt(gamma2*s2)*abs(gap), trace=row['trace'])


def conservation(rho, coupling=0., mu=1., step=.01, configuration=0):
    """Independent five-point radial derivative test of covariant conservation."""
    if rho <= 2*step or step <= 0:
        raise ValueError('Positive stencil fully inside the radial chart required')
    rows = [stress(tanh(rho+k*step), coupling, mu, configuration) for k in (-2, -1, 0, 1, 2)]
    q = rows[2]
    Bs = np.array([row['radial'] for row in rows])
    derivative = (Bs[0]-8*Bs[1]+8*Bs[3]-Bs[4])/(12*step)
    connection = (2*q['r']*(q['radial']-q['azimuthal'])
                  +q['h']/q['r']*(q['radial']-q['circle']))
    return dict(rho=rho, r=q['r'], coupling=coupling, mu=mu,
                configuration=configuration, step=step,
                Bminus2=Bs[0], Bminus1=Bs[1], Bcenter=Bs[2],
                Bplus1=Bs[3], Bplus2=Bs[4], A=q['azimuthal'], C=q['circle'],
                derivative=derivative, connection=connection,
                residual=derivative+connection)
