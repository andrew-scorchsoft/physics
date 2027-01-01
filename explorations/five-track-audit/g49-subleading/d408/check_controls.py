#!/usr/bin/env python3
"""D408 numerical/algebraic diagnostic checks (not a physical BV computation)."""
import math
from itertools import product
import numpy as np
from scipy.integrate import quad
from scipy.special import kve, gamma, roots_genlaguerre

def torus():
    for z in (1., 2., 4., 6.):
        f=lambda u: (1+u*u)**(-1.5)
        g=lambda u: (u*u-1)/(1+u*u)**2.5
        h=lambda u: 2*u/(1+u*u)**2.5
        # independent oscillatory-integral quadratures on half-line
        i0=quad(f,0,np.inf,weight='cos',wvar=z,epsabs=1e-11)[0]
        c=quad(g,0,np.inf,weight='cos',wvar=z,epsabs=1e-11)[0]
        s=quad(h,0,np.inf,weight='sin',wvar=z,epsabs=1e-11)[0]
        ratio=kve(2,z)/kve(1,z)
        assert abs((c-s)/i0-(1-2*z*(1+ratio)/3))<1e-7
        assert abs((c+s)/i0-(1+2*z*(1-ratio)/3))<1e-7
    for z in (20.,100.,500.):
        ratio=kve(2,z)/kve(1,z)
        rp=(1+ratio)/2-3/(4*z); rm=(ratio-1)/2-3/(4*z)
        assert abs(rp-rm-1)<1e-14
        assert abs(z*z*rm-3/16)<.2/z
        print("torus",z,z*z*(rp-1),z*z*rm)

def mixed():
    # Gamma-weighted quadratures, integrate conditional h with generalized Laguerre.
    # The separate direct t integration avoids inaccurate Laguerre nodes near t=0.
    for g,alpha in ((.01,20.),(.01,100.)):
        a=g/(16*math.pi**3); eps=alpha**-2; b=2*math.log(alpha)
        m1=4*math.sqrt(g)/(5*math.pi**2); m2=3*g/(10*math.pi**3)
        def A(x):
            return 2/gamma(3.5)*quad(lambda t:t**6*math.exp(-t*t)*(t/(t+math.sqrt(a)*x))**3,0,np.inf,epsabs=2e-11)[0]
        G=quad(lambda s:math.exp(-s)*A(b+s),0,40,epsabs=2e-10)[0]
        Q=2*quad(lambda z:z*z/math.sqrt(z*z+eps*eps)*A(b-math.log(z*z+eps*eps)),0,1-eps*eps/4,epsabs=2e-10)[0]
        bound=eps*eps*(1.5-math.log(eps))+m1*((1+eps*eps)*math.log1p(eps*eps)-eps*eps*math.log(eps*eps))
        assert abs(Q-G)<bound
        assert 0<=G-1+(b+1)*m1<=(b*b+2*b+2)*m2/2
        print("mixed",alpha,Q,G,abs(Q-G),bound)
    g=1e-4; alpha=lam=20.; eta=.3; L=alpha*lam; a=g/(16*math.pi**3)
    B=2*math.log(alpha/(1+1/(4*L*L))); fac=(1-1/(16*L**4)); m1=4*math.sqrt(g)/(5*math.pi**2)
    m2=3*g/(10*math.pi**3); m3=32*a**1.5/math.sqrt(math.pi)
    ts,tw=roots_genlaguerre(140,2.5); hs,hw=roots_genlaguerre(96,2)
    h=hs[None,:]*np.sqrt(a/ts[:,None])
    x=(h+.5)*eta*h/lam
    r=-16*eta*fac*np.sum(tw[:,None]*hw[None,:]*h*np.exp(-B*h)*(-np.expm1(-x)/x))/(gamma(3.5)*gamma(3))
    lead=-16*eta*fac*m1
    bound=16*eta*fac*(B*m2+eta*(m3+m2/2)/(2*lam))
    assert abs(r-lead)<bound
    print("endpoint",r,lead,abs(r-lead),bound)

def refined():
    for Q in (0.,.01,.1,.3,.5):
        E4=1+240*sum(n**3*Q**n/(1-Q**n) for n in range(1,180))
        for z in (.12,.06,.03):
            Z=16*math.sin(z/4)**4
            for n in range(1,180):
                q=Q**n
                Z*=((1-2*q*math.cos(z/2)+q*q)**4/
                    ((1-2*q*math.cos(z)+q*q)*(1-q)**6))
            residual=16*Z/z**4-(1-z*z/24+(E4+2)*z**4/3840)
            assert abs(residual)<(1+E4)*z**6/100
        print("refined",Q,E4)
    for mu,T in ((.01,1),(.01,100),(.1,1000)):
        val=quad(lambda t:-3*mu/8*math.exp(-mu*t),0,T)[0]
        assert abs(val+3/8*(-math.expm1(-mu*T)))<1e-12

if __name__=="__main__":
    torus(); mixed(); refined()
    print("D408 controls pass")
