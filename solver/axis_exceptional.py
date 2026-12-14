"""Exceptional de Sitter harmonics on the fixed ell=1 regular axis.

The explicit embedding perturbations are Lie derivatives.  One preserves
leading sources but moves boundary points, and another tends to zero at
infinity while leaving the ordinary Friedrichs form domain.  Neither is
silently identified with an instability or discarded as a small gauge mode.
"""
from math import cosh, exp, gamma, pi, sinh, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import hyp2f1


def embedding(rho, amplitude=1.):
    r = np.tanh(rho)
    h = 1/np.cosh(rho)**2
    C = amplitude
    return dict(chi=2*C*h, psi=-3*C*h, field=np.sqrt(2)*C*r*np.sqrt(h),
                radial_vector=2*C*r, slice_vector=C*(2+h),
                scalar_curvature=-16*C*r*r*h, trace=4*C*h)


def lie_amplitudes(X, slow=False):
    """(H_XX/r²,H_xixi/r²,J,psi,v,D), with delta g_AB=2H_AB Y.

    Mixed components vanish. delta a=iD Y exp(ij xi).  The j=0 choice is
    the boundary orbit above; slow=True is the analytic j=1 small-vector
    counterexample to assuming that vanishing gauges preserve form domains.
    Complex X is allowed for independent Cauchy derivative checks.
    """
    R = np.exp(X)
    x, h = R*R/(1+R*R), 1/(1+R*R)
    m = x*h
    if slow:
        j, b = 1, 2+np.sqrt(2.)
        f = R/(1+R*R)**(b/2)
        fp = (1-b*x)*f
        fpp = ((1-b*x)**2-2*b*m)*f
    else:
        j, f = 0, 2+h
        fp, fpp = -2*m, -4*m*(1-2*x)
    a = -(fpp+(3*x-1)*fp)/m
    c = (j*j*f-h*fp)/m
    J = -j*(fp+(2*x-1)*f)/m
    psi = -fp/h-f
    v = -fp/np.sqrt(2*m)
    D = -j*f/m
    return np.array([a,c,J,psi,v,D])


def killing(rho, charge=1.):
    """Smooth-axis H_xi for a Killing harmonic; its outer source is charge/4."""
    h = 1/cosh(rho)**2
    return charge*(1-h*h)/4


def trace_regular(rho, j):
    """Axis-regular homogeneous solution of div(L² grad f)=0, angular j."""
    q = abs(j)
    if not isinstance(j, int):
        raise ValueError('Use an integer harmonic')
    R, nu = sinh(rho), sqrt(1+j*j)
    a,b = (q+1+nu)/2,(q+1-nu)/2
    return R**q*hyp2f1(a,b,q+1,-R*R)


def trace_growth(j):
    q,nu = abs(j),sqrt(1+j*j)
    a = (q+1+nu)/2
    return gamma(q+1)*gamma(nu)/gamma(a)**2


def slow_trace(rho):
    """S=-D f for f=R/(1+R²)^((2+sqrt(2))/2)."""
    R, b = sinh(rho), 2+sqrt(2)
    return b*b*R/(1+R*R)**(b/2)


def slow_domain(X):
    """Norm and positive ordinary-form densities of the traceless projection.

    These auxiliary densities are NOT the physical canonical energy of a
    diffeomorphism.  They diagnose whether the round-six domain is preserved.
    Integration measure is dX; the form is Q-||Psi||^2, after Hardy completion.
    """
    from solver.axis_stability import remainder
    R,nu = np.exp(X),np.sqrt(2.)
    b = 2+nu
    x,h = R*R/(1+R*R),1/(1+R*R)
    m,B = x*h,x*(1+x)/2
    f = R/(1+R*R)**(b/2)
    y,t = 1-b*x,1-nu*x
    alpha = nu*(1-b*x/2)*f/h
    J,D = nu*f/h,-f/m
    v = -y*f/np.sqrt(2*m)
    Z = np.array([alpha,J,v,D])
    derivative = np.array([
        nu*f/h*((1-b*x/2)*t-b*m),J*t,
        -f/np.sqrt(2*m)*(y*y-2*b*m-y*(1-2*x)),
        D*(-1+(2-nu)*x)])
    scale = np.array([1.,1.,1.,np.sqrt(B)])
    logder = np.array([x,x,x,x+h*(1+2*x)/(1+x)])
    z = scale*Z
    square = scale*(derivative+logder*Z)
    return dict(norm_density=x*(z@z),
                form_density=(square@square+z@remainder(x,1)@z)/h)


def static_rhs(X, state, j=0):
    """Constant-Y sector in conformal base gauge; state=(chi,psi,v,D,primes).

    This system has two additional Einstein constraints; it is not the
    ordinary scalar operator. Prime means d/dX, X=log(sinh rho).
    """
    x,h = 1/(1+np.exp(-2*X)),1/(1+np.exp(2*X))
    m,w = x*h,np.sqrt(x*h/2)
    B = x*(1+x)/2
    Bw,Aw = 2*w*(1+2*x),-4*w
    c,p,v,D,dc,dp,dv,dD = state
    ddp = -4*x*dp+j*j*p-2*m*p+4*x*c-x*Aw*v
    ddv = -2*x*dv+(j*j+1+2*x-4*x*x)*v-2*w*dp+x*Aw*c-j*Bw*D
    ddD = -(2*x+Bw*w/B)*dD+j*j*D-j*(2*p+Bw*v/B)
    ddc = j*j*c-ddp+j*j*p-2*x*dp-2*w*dv-2*w*v+2*j*B*D+2*x*(1+x)*c
    return np.array([dc,dp,dv,dD,ddc,ddp,ddv,ddD])


def static_constraints(X, state, j=0):
    x,h = 1/(1+np.exp(-2*X)),1/(1+np.exp(2*X))
    w = np.sqrt(x*h/2)
    B,Bw = x*(1+x)/2,2*w*(1+2*x)
    c,p,v,D,dc,dp,dv,dD = state
    ddp = static_rhs(X,state,j)[5]
    return np.array([ddp+j*j*p+2*(2*x-1)*dp-2*x*dc+2*w*dv-Bw*v+2*j*B*D,
                     j*dp+j*(2*x-1)*p-j*x*c+j*w*v+B*dD])


# Analytic axis series for (chi,psi,V), where v=sqrt(x(1-x)/2)*V.
_INITIAL = np.array([
    [[1,0,0],[0,1,0],[0,0,1]],
    [[-.5,.5,-.5],[1,-.5,0],[-1,.25,1]],
    [[7/16,-1/16,-7/16],[0,3/16,0],[-11/12,1/16,11/12]],
    [[35/96,5/288,-35/96],[7/144,3/32,-7/144],[-41/48,-1/128,41/48]],
    [[2969/9216,349/9216,-2969/9216],[5/72,577/9216,-5/72],
     [-4637/5760,-1931/46080,4637/5760]]])


def constant_rhs(X, state):
    """Well-scaled j=0 even sector; removes the harmless exp(X) field factor."""
    x,h = 1/(1+np.exp(-2*X)),1/(1+np.exp(2*X))
    m = x*h
    c,p,V,dc,dp,dV = state
    ddp = -4*x*dp-2*m*p+4*x*c+2*x*m*V
    ddV = -2*h*dV+8*m*V-2*dp-4*x*c
    ddc = -ddp-2*x*dp-m*dV-2*m*h*V+2*x*(1+x)*c
    return np.array([dc,dp,dV,ddc,ddp,ddV])


def constant_initial(X, basis):
    x,h = 1/(1+np.exp(-2*X)),1/(1+np.exp(2*X))
    coeff = _INITIAL@np.asarray(basis)
    value = sum(v*x**n for n,v in enumerate(coeff))
    prime = sum(2*n*h*v*x**n for n,v in enumerate(coeff))
    return np.r_[value,prime]


def constant_shoot(tolerance=1e-11, end=10., start=-8.):
    """Numerical response matrix of regular j=0 static perturbations.

    The two columns are (chi0,psi0,V0)=(0,1,0),(0,0,1).
    A nonzero determinant is numerical evidence, not an interval proof.
    """
    solutions=[]
    for basis in ((0,1,0),(0,0,1)):
        sol=solve_ivp(constant_rhs,(start,end),constant_initial(start,basis),
                      rtol=tolerance,atol=tolerance*.01,method='DOP853',dense_output=True)
        if not sol.success:
            raise ArithmeticError(sol.message)
        solutions.append(sol)
    return solutions


def static_response(X, solutions):
    k = sqrt(5)-1
    out=[]
    for sol in solutions:
        state=sol.sol(X)
        ddV=constant_rhs(X,state)[5]
        out.append((state[0]*exp(-k*X),state[5]-ddV/k))
    A,B=np.array(out).T
    return dict(radion_psi=A[0],radion_field=A[1],log_psi=B[0],log_field=B[1],
                determinant=A[0]*B[1]-A[1]*B[0],conditioned_log=B[0]-A[0]/A[1]*B[1])
