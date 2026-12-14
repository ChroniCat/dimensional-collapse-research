"""Independent 4D equations and boundary checks for exceptional harmonics."""
import unittest
from math import asinh, cosh, exp, pi, sinh, sqrt
import numpy as np
from scipy.integrate import quad

from solver import axis_exceptional as ex
from validation.test_axis_stability import ricci


def cauchy(fun, X):
    # Derivatives of analytic amplitudes without differentiating field equations.
    theta=2*pi*np.arange(32)/32
    radius=.025
    samples=np.array([fun(X+radius*np.exp(1j*t)) for t in theta])
    value=fun(X).real
    first=(samples*np.exp(-1j*theta[:,None])).mean(axis=0).real/radius
    second=2*(samples*np.exp(-2j*theta[:,None])).mean(axis=0).real/radius**2
    return value,first,second


def equation_residual(X,j,amplitudes,Y=(1.,0.,0.,0.,0.)):
    """Original Einstein and both scalar equations from coordinate metric jets.

    Y=(value,tau derivative,phi derivative,tau² derivative,phi² derivative)
    is evaluated at tau=phi=xi=0; it need not be an ordinary harmonic.
    """
    amp,first,second=amplitudes
    y,yt,yf,ytt,yff=Y
    x,h=1/(1+np.exp(-2*X)),1/(1+np.exp(2*X))
    m=x*h
    G=np.diag([x,x,-1/h,1/h])
    scale=np.diag([x,x,1/h,1/h])
    warp=2*np.diag([h,h,x,x])
    warp2=2*np.diag([-2*m,-2*m,2*m,2*m])+warp@warp
    def metric(z):
        a,b,J,p,v,D=z
        return 2*np.array([[a,1j*J,0,0],[1j*J,b,0,0],
                           [0,0,-p,0],[0,0,0,p]])
    H,I,J=map(lambda a:scale@metric(a),(amp,first,second))
    HX=warp@H+I
    HXX=warp2@H+2*warp@I+J
    w=np.arcsin(np.sqrt(x))/sqrt(2)
    wp=np.sqrt(m/2)
    wpp=wp*(1-2*x)
    def scalar_jets(a,ap,app):
        grad=np.array([ap*y,1j*j*a*y,a*yt,a*yf])
        dd=np.zeros((4,4),complex)
        dd[0,0]=app*y
        dd[0,1]=dd[1,0]=1j*j*ap*y
        dd[0,2]=dd[2,0]=ap*yt
        dd[0,3]=dd[3,0]=ap*yf
        dd[1,1]=-j*j*a*y
        dd[1,2]=dd[2,1]=1j*j*a*yt
        dd[1,3]=dd[3,1]=1j*j*a*yf
        dd[2,2],dd[3,3]=a*ytt,a*yff
        return grad,dd
    vg,vdd=scalar_jets(amp[4],first[4],second[4])
    ag,add=scalar_jets(1j*amp[5],1j*first[5],1j*second[5])
    def residual(e):
        g=G+e*y*H
        dg=np.zeros((4,4,4),complex)
        ddg=np.zeros((4,4,4,4),complex)
        dg[0]=warp@G+e*y*HX
        dg[1]=e*1j*j*y*H
        dg[2],dg[3]=e*yt*H,e*yf*H
        ddg[0,0]=warp2@G+e*y*HXX
        for a,k in ((1,1j*j*y),(2,yt),(3,yf)):
            ddg[0,a]=ddg[a,0]=e*k*HX
        ddg[1,1]=-e*j*j*y*H
        ddg[1,2]=ddg[2,1]=e*1j*j*yt*H
        ddg[1,3]=ddg[3,1]=e*1j*j*yf*H
        ddg[2,2]=e*ytt*H
        ddg[2,2,3,3]+=2*(G[3,3]+e*y*H[3,3])
        ddg[3,3]=e*yff*H
        dw=np.array([wp,0,0,0])+e*vg
        ddw=np.diag([wpp,0,0,0])+e*vdd
        da=np.array([0,1,0,0])+e*ag
        dda=e*add
        wnow=w+e*y*amp[4]
        q=np.sin(sqrt(2)*wnow)**2
        A=-1-q
        B=q*(1+q)/2
        Aw=-2*sqrt(2)*np.sin(sqrt(2)*wnow)*np.cos(sqrt(2)*wnow)
        Bw=-Aw*(1+2*q)/2
        ein=ricci(g,dg,ddg)-2*np.outer(dw,dw)-2*B*np.outer(da,da)-A*g
        inv=np.linalg.inv(g)
        ch=np.einsum('il,jkl->ijk',inv,(dg+dg.swapaxes(0,1)-dg.transpose(1,2,0))/2)
        boxw=np.einsum('ab,ab',inv,ddw-np.einsum('cab,c->ab',ch,dw))
        boxa=np.einsum('ab,ab',inv,dda-np.einsum('cab,c->ab',ch,da))
        ew=2*boxw-Aw-Bw*(da@inv@da)
        ea=B*boxa+Bw*(dw@inv@da)
        return np.r_[(ein/(1+abs(G))).ravel(),ew,ea]
    step=1e-5
    return (residual(step)-residual(-step))/(2*step)


class AxisExceptional(unittest.TestCase):
    def test_embedding_and_slow_lie_original_equations(self):
        jets=((1,0,0,1,-1),(0,1,0,0,0),(0,0,1,0,0))
        for X in (-1.5,.2,1.5):
            for slow in (False,True):
                amp=cauchy(lambda z:ex.lie_amplitudes(z,slow),X)
                for Y in jets:
                    residual=equation_residual(X,int(slow),amp,Y)
                    self.assertLess(np.max(abs(residual)),1e-6,(X,slow,Y,residual))

    def test_static_equations_keep_missing_constraints(self):
        for X in (-1.2,.2,1.3):
            for j in (0,1,3):
                x,h=1/(1+exp(-2*X)),1/(1+exp(2*X))
                w=sqrt(x*h/2);B=x*(1+x)/2;Bw=2*w*(1+2*x)
                state=np.array([.2,-.3,.1,.15,0.,.4,-.2,0.])
                c,p,v,D,dc,dp,dv,dD=state
                ddp=ex.static_rhs(X,state,j)[5]
                state[4]=(ddp+j*j*p+2*(2*x-1)*dp+2*w*dv-Bw*v+2*j*B*D)/(2*x)
                state[7]=(-j*dp-j*(2*x-1)*p+j*x*c-j*w*v)/B
                np.testing.assert_allclose(ex.static_constraints(X,state,j),0,atol=1e-14)
                second=ex.static_rhs(X,state,j)[4:]
                def amplitudes(z):
                    c,p,v,D=z
                    return np.array([c,c,0,p,v,D])
                jet=tuple(amplitudes(z) for z in (state[:4],state[4:],second))
                residual=equation_residual(X,j,jet)
                self.assertLess(np.max(abs(residual)),2e-6,(X,j,residual))

    def test_nonzero_trace_moment(self):
        nu=sqrt(2)
        integral=quad(lambda rho:ex.trace_regular(rho,1)*ex.slow_trace(rho)*np.tanh(rho),
                      0,22,epsabs=2e-11,epsrel=2e-11)[0]
        self.assertAlmostEqual(integral,2*nu*ex.trace_growth(1),places=9)
        b=2+nu
        for X in (-2.,0.,2.,5.):
            a,c,*_=ex.lie_amplitudes(X,True)
            f=exp(X)/(1+exp(2*X))**(b/2)
            self.assertAlmostEqual((a+c)/(b*b*f),1,places=8)
        self.assertGreater(integral,1)

    def test_killing_charge_and_boundary_orbit(self):
        for rho in (.1,.5,1.,3.):
            d=.0001
            derivative=(ex.killing(rho+d)-ex.killing(rho-d))/(2*d)
            expected=np.tanh(rho)/cosh(rho)**4
            self.assertAlmostEqual(derivative,expected,places=7)
        self.assertEqual(ex.killing(0),0)
        self.assertAlmostEqual(ex.killing(10),.25,places=12)
        f=ex.embedding(8)
        self.assertAlmostEqual(f['radial_vector'],2,places=6)
        self.assertAlmostEqual(f['slice_vector'],2,places=6)
        self.assertLess(abs(f['psi']),2e-6)
        # V=partial_phi is Killing. Independently rebuild the full Ricci
        # tensor for delta g_xi,phi=L^2 H_xi at tau=0.
        for X in (-1.5,.2,1.5):
            x,h=1/(1+exp(-2*X)),1/(1+exp(2*X));m=x*h
            G=np.diag([x,x,-1/h,1/h])
            warp=2*np.diag([h,h,x,x])
            warp2=2*np.diag([-2*m,-2*m,2*m,2*m])+warp@warp
            K=(1/h-h)/4
            Kp,Kpp=.5*x*(1/h+h),x/h+m*(1-2*x)
            def residual(e):
                g=G.copy();g[1,3]=g[3,1]=e*K
                dg=np.zeros((4,4,4));ddg=np.zeros((4,4,4,4))
                dg[0],ddg[0,0]=warp@G,warp2@G
                dg[0,1,3]=dg[0,3,1]=e*Kp
                ddg[0,0,1,3]=ddg[0,0,3,1]=e*Kpp
                ddg[2,2,3,3]=2/h
                ddg[2,2,1,3]=ddg[2,2,3,1]=2*e*K
                dw,da=np.array([sqrt(m/2),0,0,0]),np.array([0,1,0,0])
                return (ricci(g,dg,ddg)-2*np.outer(dw,dw)
                        -x*(1+x)*np.outer(da,da)+(1+x)*g)
            step=1e-5
            self.assertLess(np.max(abs((residual(step)-residual(-step))/(2*step))),1e-7)

    def test_constant_axis_series_and_gauge_solution(self):
        for X in (-4.,0.,3.):
            x,h=1/(1+exp(-2*X)),1/(1+exp(2*X))
            m=x*h
            state=np.array([h,x,1.,-2*m,2*m,0.])
            got=ex.constant_rhs(X,state)
            want=np.array([-2*m,2*m,0.,-4*m*(1-2*x),4*m*(1-2*x),0.])
            np.testing.assert_allclose(got,want,atol=4e-15)
        sol=ex.constant_shoot(1e-11,end=8.)
        a,b=ex.static_response(6,sol),ex.static_response(8,sol)
        self.assertTrue(.80<b['determinant']<.82)
        self.assertLess(abs(a['determinant']-b['determinant']),.001)


if __name__=='__main__':
    unittest.main()
