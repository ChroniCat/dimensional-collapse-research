"""Independent field-equation, spectral, and exact-polynomial checks on the cap."""
from math import asinh, atan, cos, exp, log, pi, sin, sqrt, tanh
import unittest
import numpy as np
from scipy.integrate import quad

from solver import axis_stability as st
from validation.axis_stability_proof import certificate, polynomial_matrix


def derivatives(fun, x, h=1e-4):
    a,b,c,d,e = (np.asarray(fun(x+i*h)) for i in (-2,-1,0,1,2))
    return c, (a-8*b+8*d-e)/(12*h), (-a+16*b-30*c+16*d-e)/(12*h*h)


def ricci(g, dg, ddg):
    inv = np.linalg.inv(g)
    dinv = -inv@dg@inv
    def chi(d):
        return (d+d.swapaxes(0, 1)-d.transpose(1, 2, 0))/2
    ch = np.einsum('il,jkl->ijk', inv, chi(dg))
    dch = np.array([np.einsum('il,jkl->ijk', v, chi(dg))
                    +np.einsum('il,jkl->ijk', inv, chi(u))
                    for v, u in zip(dinv, ddg)])
    return (np.einsum('iijk->jk', dch)-np.einsum('jiki->jk', dch)
            +np.einsum('iim,mjk->jk', ch, ch)-np.einsum('ijm,mik->jk', ch, ch))


class AxisStability(unittest.TestCase):
    def test_exact_polynomial_certificate(self):
        self.assertEqual(len(certificate()), 12)
        for k in (0,1,2):
            P = polynomial_matrix(k)
            for x in (.001,.2,.5,.9,.999):
                got = np.array([[sum(float(c)*x**i for i,c in enumerate(p)) for p in row] for row in P])
                D = np.diag([1.,1.,sqrt(2*x/(1-x)),sqrt(2*x*(1+x))])
                want = np.diag([1.,1.,1-x,1+x])@D@st.remainder(x,k)@D
                np.testing.assert_allclose(got,want,atol=2e-13,rtol=1e-12)

    def test_operator_transformation(self):
        # A compact polynomial trial in the original X coordinate.
        k, lo, hi = 1, .2, 1.2
        def psi(b):
            return ((b-lo)*(hi-b))**3*np.array([1.,-.4, .7+b,1+b*b])
        def original(b):
            z = psi(b)/st.scale(b)
            _, zb, _ = derivatives(lambda v:psi(v)/st.scale(v),b)
            drift, matrix, m, G = st.system(log(np.tan(b)),k)
            dX = 1/(sin(b)*cos(b))
            zX = zb/dX
            L2 = 1/cos(b)**2
            return L2*(G@(zX*zX+z*(matrix@z)))*dX
        def transformed(b):
            y, dy, _ = derivatives(psi,b)
            return dy@dy+y@(st.schrodinger(b,k)@y)
        a,b = (quad(fun,lo,hi,epsabs=1e-13,epsrel=1e-11)[0] for fun in (original,transformed))
        self.assertAlmostEqual(a/b,1,places=9)

    def test_vector_equations(self):
        for j,n in ((0,1),(0,2),(1,0),(1,2),(2,0),(4,1)):
            lam,_,physical = st.vector_mode(.2,j,n)
            self.assertTrue(physical)
            for beta in (.15,.5,1.,1.35):
                p,dp,ddp=derivatives(lambda b:st.vector_mode(sin(b),j,n)[1],beta)
                residual=-ddp-(1/np.tan(beta)-3*np.tan(beta))*dp
                residual+=(j*j/(sin(beta)*cos(beta))**2-lam-2)*p
                self.assertLess(abs(residual),2e-6)
            if n:
                inner=quad(lambda r:r*(1-r*r)*st.vector_mode(r,j,n)[1]*st.vector_mode(r,j,0)[1],0,1,
                           epsabs=1e-13)[0]
                self.assertLess(abs(inner),2e-11)
        self.assertEqual(st.vector_mode(.2,0,0),(-2.,1.,False))
        self.assertAlmostEqual(st.vector_mode(.2,1,0)[0],4*sqrt(2))

    def test_asymptotic_source_masses(self):
        w0=pi/(2*sqrt(2))
        def pot(v):
            u,w=v
            A=-2+cos(sqrt(2)*w)**2
            B=sin(sqrt(2)*w)**2*(1-.5*cos(sqrt(2)*w)**2)
            return A*exp(-2*u)+B*exp(-4*u)
        h=1e-4
        uu=(pot((h,w0))-2*pot((0,w0))+pot((-h,w0)))/(2*h*h)
        ww=(pot((0,w0+h))-2*pot((0,w0))+pot((0,w0-h)))/(2*h*h)
        self.assertAlmostEqual(uu,4.,places=6)
        self.assertAlmostEqual(ww,-1.,places=6)
        for k in (0,1,2,4):
            V=st.system(10,k)[1]
            s=sqrt(1+k*k)
            expected=sorted([k*k-1,k*k+4,(s-2)**2-1,(s+2)**2-1])
            np.testing.assert_allclose(sorted(np.linalg.eigvals(V).real),expected,atol=2e-6)

    def test_original_einstein_equations(self):
        # Reconstruct 4D Ricci directly from coordinate metric jets.
        # The k=0 case does not divide the mixed constraint by k.
        lam=-3.5
        for X in (-1.2,.2,1.3):
            for k,sector in ((0,'even'),(0,'odd'),(1,'mixed'),(3,'mixed')):
                b=st.background(X)
                a,p,w=b['up'],b['pp'],b['wp']
                r,L,B,Bw=b['r'],b['L'],b['B'],b['Bw']
                ap,pp,wp=-2*b['m'],2*b['m'],w*(1-2*b['x'])
                drift,V,m,_=st.system(X,k)
                U=np.array([.4,.1,-.3,.25])
                dU=np.array([0.,-.2,.6,.13])
                def acc():
                    return (V-lam*m*np.eye(4))@U-drift*dU
                if k:
                    def jet(jp):
                        dU[1]=jp
                        dU[0]=((acc()[1]+2*a*dU[1]+(2*ap+k*k)*U[1]
                                 -2*B*dU[3]-2*Bw*w*U[3])/(2*k)-a*U[0]+w*U[2])
                        ddU=acc()
                        psi=(dU[1]+2*a*U[1]-2*B*U[3])/k-U[0]
                        psip=dU[0]+2*a*U[0]-k*U[1]-2*w*U[2]
                        psipp=ddU[0]+2*a*dU[0]+2*ap*U[0]-k*dU[1]-2*w*dU[2]-2*wp*U[2]
                        tr=(psipp+2*p*psip+((lam+2)*m-k*k)*psi
                            -2*(pp+2*p*p-2*a*p)*U[0]+(r*r*b['Aw']-4*p*w)*U[2])
                        return tr,ddU,psi,psip,psipp
                    tr0,tr1=jet(0)[0],jet(1)[0]
                    _,ddU,psi,psip,psipp=jet(tr0/(tr0-tr1))
                elif sector == 'odd':
                    # At j=0 the nonzero J,D sector has its own first-order
                    # mixed constraint and its derivative. Keep both fields
                    # nonzero rather than silently removing this polarization.
                    U[[0,2]]=0.
                    dU[[0,2]]=0.
                    dU[1]=-2*a*U[1]+2*B*U[3]
                    dU[3]=(2-lam*m/(2*B))*U[1]
                    ddU=acc()
                    psi=psip=psipp=0.
                else:
                    U[[1,3]]=0.
                    dU[[1,3]]=0.
                    dU[0]=.17
                    ddU=acc()
                    psip=dU[0]+2*a*U[0]-2*w*U[2]
                    psipp=ddU[0]+2*a*dU[0]+2*ap*U[0]-2*w*dU[2]-2*wp*U[2]
                    psi=(-psipp-2*p*psip+2*(pp+2*p*p-2*a*p)*U[0]
                         -(r*r*b['Aw']-4*p*w)*U[2])/((lam+2)*m)
                def metric(u,t):
                    return 2*np.array([[u[0],1j*u[1],0,0],[1j*u[1],-u[0],0,0],
                                       [0,0,-t,0],[0,0,0,t]])
                G=np.diag([r*r,r*r,-L*L,L*L])
                scale=np.diag([r*r,r*r,L*L,L*L])
                D=2*np.diag([a,a,p,p])
                DD=2*np.diag([ap,ap,pp,pp])+D@D
                H=scale@metric(U,psi)
                I=scale@metric(dU,psip)
                J=scale@metric(ddU,psipp)
                def pert(e):
                    dg=np.zeros((4,4,4),complex)
                    ddg=np.zeros((4,4,4,4),complex)
                    dg[0]=D@G+e*(D@H+I)
                    dg[1],dg[2]=e*1j*k*H,e*.7*H
                    ddg[0,0]=DD@G+e*(DD@H+2*D@I+J)
                    ddg[0,1]=ddg[1,0]=e*1j*k*(D@H+I)
                    ddg[0,2]=ddg[2,0]=e*.7*(D@H+I)
                    ddg[1,1]=-e*k*k*H
                    ddg[1,2]=ddg[2,1]=e*.7j*k*H
                    ddg[2,2]=-e*lam*H
                    ddg[2,2,3,3]+=2*(G[3,3]+e*H[3,3])
                    dw=np.array([w,0.,0.,0.])+e*np.array([dU[2],1j*k*U[2],.7*U[2],0.])
                    da=np.array([0.,1.,0.,0.])+e*np.array([1j*dU[3],-k*U[3],.7j*U[3],0.])
                    return (ricci(G+e*H,dg,ddg)-2*np.outer(dw,dw)
                            -2*(B+e*Bw*U[2])*np.outer(da,da)
                            -(b['A']+e*b['Aw']*U[2])*(G+e*H))
                step=1e-6
                residual=(pert(step)-pert(-step))/(2*step)
                self.assertLess(np.max(abs(residual)/(1+abs(G))),5e-7,(X,k,sector,residual))


if __name__=='__main__':
    unittest.main()
