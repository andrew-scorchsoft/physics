# exact O(eps^2) shift of chemical potential of n=0 star in AdS4: mu(Q)=De/q+cQ. charge q2 where c=0
import mpmath as mp
mp.mp.dps=25
def coef(D):
    # variable x: r=tan x; phi=cos^D
    f=lambda r:(1+r*r)**(-mp.mpf(D)/2); fp=lambda r:-D*r*(1+r*r)**(-mp.mpf(D)/2-1); m2=D*(D-3)
    q=lambda a,b,F:mp.quad(lambda x:F(mp.tan(x))/mp.cos(x)**2,[a,(a+b)/2,b])
    pi2=mp.pi/2
    n=60
    # do with Gauss-Legendre in x, cumulative via high-order ODE-free quad: use Chebyshev-like nested GL
    import numpy as np
    xs,ws=np.polynomial.legendre.leggauss(n)
    def I(F,a,b):
        s=0
        for x,w in zip(xs,ws):
            t=(a+b)/2+(b-a)/2*x; s+=w*F(np.tan(t))/np.cos(t)**2
        return s*(b-a)/2
    f=lambda r:(1+r*r)**(-D/2.);fp=lambda r:-D*r*(1+r*r)**(-D/2.-1)
    P2=np.pi/2
    X=lambda r:I(lambda s:2*s*(D*D*f(s)**2/(1+s*s)**2+fp(s)**2),np.arctan(r),P2)
    M=lambda r:I(lambda s:s*s*(D*D*f(s)**2/(1+s*s)+(1+s*s)*fp(s)**2+m2*f(s)**2),0,np.arctan(r))
    qe=lambda r:I(lambda s:s*s*2*f(s)**2*D/(1+s*s),0,np.arctan(r)) # times q
    # a(r)=int_r^inf q*qe/s^2
    aint=lambda r:I(lambda s:qe(s)/s**2,np.arctan(r),P2)
    # delta terms: ln N=s-X, ln sqrtg=s ; s=-M/(r g)
    def grav(r):
        g=1+r*r;s=-M(r)/(r*g);x=X(r)
        return r*r*(g*fp(r)**2*(2*s-x)+m2*f(r)**2*(-x)+D*D*f(r)**2/g*(2*s-x)) # -mu0^2q^2 /(N sqrtg): delta = -(-(2s-x))
    def em(r): return r*r*2*D*D*f(r)**2/(1+r*r)*aint(r)/(D) # -2 q^2 A0 dA f^2/g, A0=D/q,dA=-q aint => +2 D q^2 aint
    nrm=I(lambda r:2*D*r*r*f(r)**2/(1+r*r),0,P2)  # coefficient of -q*dmu
    G=I(grav,0,P2);E=I(em,0,P2)*1.0
    E=I(lambda r:2*D*r*r*f(r)**2/(1+r*r)*aint(r),0,P2)
    Qtot=I(lambda s:s*s*2*f(s)**2*D/(1+s*s),0,P2)
    return G,E,nrm,Qtot
if __name__=="__main__":
    for D in [2,3.0001,4,5,6,7,8,10,20,40,80]:
        G,E,nm,Q=coef(D)
        # G + q^2 E - q dmu nrm=0 ; Q= q*Qtot*eps^2 ; dmu=(G+q^2E)/(q nrm)
        q2=(-G/E)**.5
        cD=(G+D*D*E)/(D*nm)/(D*Q)
        print("Delta=%g q2/Delta=%.6f  Delta-q2=%.4f c(q=Delta)=%.5f"%(D,q2/D,D-q2,cD))
