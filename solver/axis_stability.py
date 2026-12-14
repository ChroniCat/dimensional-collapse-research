"""Ordinary gravitational channels on the fixed ell=1 regular-axis solution."""
from math import sqrt
import numpy as np
from scipy.special import eval_jacobi


def background(X):
    """X = log(sinh rho), so dX = d rho / r. All derivatives are d/dX."""
    x = 1/(1+np.exp(-2*X))
    h, root = 1-x, np.sqrt(x*(1-x))
    return dict(x=x, r=np.sqrt(x), L=1/np.sqrt(h), m=x*h, up=h, pp=x,
                wp=root/np.sqrt(2), B=x*(1+x)/2, A=-1-x,
                Bw=np.sqrt(2)*(1+2*x)*root, Aw=-2*np.sqrt(2)*root)


def system(X, k):
    """Four-component polar drift, potential, eigenvalue weight and field metric."""
    b = background(X)
    x, h = b['x'], 1-b['x']
    B, root = b['B'], np.sqrt(x*h)
    U, V = 4-6*x*h, 1+4*x-6*x*x
    R, S = 4*np.sqrt(2)*x*root, 4*x*x
    Bw = b['Bw']
    matrix = np.array([[U, 4*k*(2*x-1), R, 0],
                       [4*k*(2*x-1), U, 0, S],
                       [R, 0, V, -k*Bw],
                       [0, S/B, -k*Bw/B, 4*B]])+k*k*np.eye(4)
    drift = np.array([2*x]*3+[2*x+2*h*(1+2*x)/(1+x)])
    return drift, matrix, x*h, np.array([1., 1., 1., B])


def remainder(x, k):
    """M for Q-||Psi||² = square + integral Psi* M Psi / [x(1-x)]."""
    if not 0 < x < 1:
        raise ValueError('Use 0 < x < 1')
    h, B = 1-x, x*(1+x)/2
    d = k*k+6*x*x-5*x+4
    M = np.diag([d, d, k*k+1+5*x-6*x*x,
                 k*k+4*B+x+h*h*(4*x*x+6*x+1)/(1+x)**2])
    M[0, 1] = M[1, 0] = 4*k*(2*x-1)
    M[0, 2] = M[2, 0] = 4*np.sqrt(2)*x*np.sqrt(x*h)
    M[1, 3] = M[3, 1] = 4*np.sqrt(2)*x*np.sqrt(x/(1+x))
    M[2, 3] = M[3, 2] = -2*k*(2*x+1)*np.sqrt(h/(1+x))
    return M


def schrodinger(beta, k):
    """Self-adjoint operator on unweighted d beta, 0 < beta < pi/2."""
    x, h = np.sin(beta)**2, np.cos(beta)**2
    return remainder(x, k)/(x*h) + (-.25/x-.25/h)*np.eye(4)


def scale(beta):
    """Psi = scale * (alpha, j_amp, delta_w, D)."""
    x = np.sin(beta)**2
    return np.sqrt(np.tan(beta))*np.array([1., 1., 1., np.sqrt(x*(1+x)/2)])


def vector_mode(r, j, n):
    """P master function. The j=n=0 state cannot satisfy both metric boundaries."""
    if not (0 <= r <= 1 and isinstance(j, int) and isinstance(n, int) and n >= 0):
        raise ValueError('Use a radius in [0,1] and integer mode labels')
    j = abs(j)
    nu = sqrt(1+j*j)
    eigen = (1+j+nu+2*n)**2-6
    mode = r**j*(1-r*r)**((nu-1)/2)*eval_jacobi(n, j, nu, 1-2*r*r)
    return eigen, float(mode), bool(j or n)


def vacuum(j):
    """Physical polar masses in the asymptotic AdS3 x circle of radius one."""
    return j*j-1., j*j+4.
