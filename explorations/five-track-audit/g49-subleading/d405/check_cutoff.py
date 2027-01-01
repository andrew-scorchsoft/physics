"""Finite-q2 Ramond collar and its signed massive complement.

No use of the expected a1.  The pair B, B0 are the same-section vertical
primitive and its q2=0 massless residue in D404's S units.  Two independent
integrations of d(B-B0) are compared: local differentiated integrand and
boundary quadrature.  Full global physical measure is NOT checked.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


def jets(y, Q, alpha, lam, nmax=8, eps_shape=0.):
    L=alpha*lam
    C=(.5-3/(8*L**2))*(4*L**2+1)/(4*L**2-1)
    b=np.exp(y)
    s=2*b/(1+b*b); c=(1-b*b)/(1+b*b)
    # Left half profile with matched f(b0), f(1)=0 and reflected right.
    sigma=2*L*b
    extra=(sigma-1)**2/sigma**3
    dextra=(sigma-1)*(3-sigma)/sigma**3
    f=(C+eps_shape*extra)*c
    df=-(C+eps_shape*extra)*s*s+eps_shape*dextra*c
    h0=1/(alpha*L*s); k0=h0*c-f/alpha
    dk0=-h0-df/alpha
    h=h0*np.sqrt(Q); k=k0*np.sqrt(Q); dk=dk0*np.sqrt(Q)
    R=1+h*h-k*k
    D=np.sqrt(R*R-4*h*h)
    rho=2*h/(R+D); v=rho*rho
    # actual plumbing T=acosh(R/(2*h)), partials at fixed beta and q2
    Ty=(c*R-2*c*h*h-2*k*dk)/D
    TQ=(Q*(h0*h0-k0*k0)-1)/(2*Q*D)
    r=b*np.sqrt((1-(h+k)**2)/(1-(h-k)**2)); u=2*np.arctan(r)
    Z=(b-r)/(b+r) # average angle image, Möbius
    P=16
    K=-.5/np.tan(u)
    for m in range(1,nmax+1):
        P=P*((1+v**m)/(1-v**m))**8
        K=K+np.sin(2*m*u)*(4*Z**(2*m)/(1-v**(2*m))-2*v**m/(1-v**m))
    F=-P*K; F0=8*c/s
    # Stable difference in TQ (subtract the exact q2=0 Laurent part).
    # 2Q*(TQ + 1/(2Q)) = (D-(1-h*h+k*k))/D
    # D^2-(1-h*h+k*k)^2 = -4*k*k, exactly.
    dTQ=-2*k0*k0/(D*(D+1-h*h+k*k))
    assert np.max(np.abs((TQ+1/(2*Q))-dTQ)) < 2e-7
    dF=F-F0
    By=dF*c+F*(Ty-c)
    BQ=-dF/(2*Q)+F*dTQ
    return By,BQ


def compare(alpha, lam, n=90, eps_shape=0.):
    L=alpha*lam; y0=-np.log(2*L)
    wall=2*quad(lambda y: jets(y,1.,alpha,lam,eps_shape=eps_shape)[0].real,y0,0,epsabs=1e-7,epsrel=1e-9)[0]
    # BQ vanishes on the reflection plane y=0, and the two outer edge
    # orientations both give -integral BQ(y0,Q).
    end=-2*quad(lambda q: jets(y0,q,alpha,lam,eps_shape=eps_shape)[1].real,0,1,epsabs=1e-7,epsrel=1e-8)[0]
    # Differentiate the exact local one-form directly via holomorphic
    # complex-step; not evaluating Stokes' boundary integral a second time.
    a,w=roots_legendre(n)
    Y=(a[:,None]+1)*(-y0)/2+y0; Q=(a[None,:]+1)/2
    eps=1e-20
    dBy_dQ=jets(Y,Q+eps*1j,alpha,lam,eps_shape=eps_shape)[0].imag/eps
    dBQ_dy=jets(Y+eps*1j,Q,alpha,lam,eps_shape=eps_shape)[1].imag/eps
    massive=2*(-y0)/4*(w @ (dBQ_dy-dBy_dQ) @ w)
    return wall,massive,end


def analytic():
    import sympy as sp
    z=sp.symbols('z',real=True)
    wall=16*sp.integrate(20*z*z-2*z,(z,0,1))
    # endpoint BQ=-4f1-8cot x*k0^2, f1(near end)=(16+1)*L/alpha^2;
    # the reflection reverses the primitive and its boundary orientation.
    end=2*(4*(16+1)+8*sp.Rational(1,4))
    assert wall==sp.Rational(272,3) and end==140 and end-wall==sp.Rational(148,3)
    print('analytic coefficient: wall, massive central strip, two ends =',wall,end-wall,end)

if __name__=='__main__':
    analytic()
    for alpha,lam in [(20,20),(80,80),(160,160),(320,320),(640,640),(160,2),(640,2)]:
        wall,massive,end=compare(alpha,lam)
        print(f'alpha={alpha:4} lambda={lam:4}: wall shift {wall:12.7f} massive {massive:12.7f} ends {end:12.7f} closure error {wall+massive-end:+.3g}')
        assert abs(wall+massive-end)<2e-4
        if alpha==640 and lam==640:
            assert abs(wall-272/3)<.01
            assert abs(massive-148/3)<.03
            assert abs(end-140)<.04

    for shape in (-.7,.7,2.):
        wall,massive,end=compare(320,320,eps_shape=shape)
        want=272/3-4*shape/3-16*shape*shape/105
        print(f'profile {shape:+.2f}: wall {wall:.6f} (expected {want:.6f}), massive {massive:.6f}, ends {end:.6f}; closure {wall+massive-end:+.2g}')
        assert abs(wall-want)<.01 and abs(end-140)<.01 and abs(wall+massive-end)<2e-4


def side_components(q1, Q, alpha, lam):
    """Actual CO-O(OO) sewn map (2.69),(2.82),(2.84),(2.88).
    q1 is the CO plumbing parameter and Q=q2 the loop plumbing.

    The exact antighost tangent is d/dQ at fixed q1.  The old cubic
    PCO maps to z=i*sqrt(3)*beta; w=-i log((z-r)/(z+r)).  Return
    q2-ground-subtracted NS-side primitive and R-neck primitive.
    """
    import mpmath as mp
    Q=mp.mpf(Q); q1=mp.mpf(q1); a=mp.mpf(alpha); L=a*lam
    b=q1/(2*L); x=2*mp.atan(b); c=mp.cos(x); s=mp.sin(x)
    h0=1/a; k0=1/(2*a)
    h=mp.sqrt(Q)*h0; k=mp.sqrt(Q)*k0
    R=1+h*h-k*k; D=mp.sqrt(R**2-4*h*h)
    rho=2*h/(R+D); v=rho*rho
    r=b*mp.sqrt((1-(h+k)**2)/(1-(h-k)**2)); u=2*mp.atan(r)
    p=2*mp.atan(r/(mp.sqrt(3)*b)); p0=mp.pi/3
    Z=(b-r)/(b+r)
    P2=16*mp.fprod(((1+v**m)/(1-v**m))**8 for m in range(1,9))
    K=-mp.cot(u)/2+mp.fsum(mp.sin(2*m*u)*(4*Z**(2*m)/(1-v**(2*m))-2*v**m/(1-v**m)) for m in range(1,9))
    FR=-P2*K; FR0=8*mp.cot(x)
    E=lambda w: 2*mp.jtheta(1,w/2,rho)/mp.jtheta(1,0,rho,1)
    theta=lambda nu,w:mp.jtheta(nu,w/2,rho)
    eta12=rho*mp.fprod((1-v**m)**12 for m in range(1,9))
    def NS(nu):
        th0=theta(nu,0); P=th0**4/eta12
        return P*theta(nu,2*u)/th0/E(2*u)*theta(nu,p-u)*E(p+u)/(theta(nu,p+u)*E(p-u))
    FNS=NS(4)-NS(3)
    base=mp.sin((p0+x)/2)/(2*mp.sin(x)*mp.sin((p0-x)/2))
    FNS0=base*(-16+8*mp.sin(x)**2-8*mp.sin(p0)*mp.sin(x))
    dTQ=-2*k0*k0/(D*(D+1-h*h+k*k))
    def projected(F,F0):return -(F-F0)/(2*Q)+F*dTQ
    return projected(FNS,FNS0),projected(FR,FR0)


def side_test():
    import mpmath as mp
    mp.mp.dps=45
    pts,weights=roots_legendre(36)
    for a in (20,80,160,320,640):
        ns=mp.mpf(0); rr=mp.mpf(0)
        for q,w in zip((pts+1)/2,weights/2):
            fn,fr=side_components(1,q,a,a)
            ns+=fn*mp.mpf(w); rr+=fr*mp.mpf(w)
        # interface orientation: on left ∫−B_NS; twice by reflection.
        print(f'side alpha={a:4}: NS interface {-2*float(ns):12.8f}, R end {2*float(rr):12.8f}, side total {2*float(ns+rr):+.3g}')
        if a==640:
            assert abs(2*float(ns)-140)<.1
            assert abs(2*float(ns+rr))<.1
    for q1 in (1,.1,.01,.001):
        fn,fr=side_components(q1,.6,320,320)
        print('side q1=',q1,' full massive primitive F',float(fn+fr),' individual norm',float(abs(fn)+abs(fr)))
        assert abs(fn+fr)<.1

if __name__=='__main__':side_test()


def side_limit(Q,alpha):
    """q1=0 finite spin-summed primitive: sum common 1/(2u) poles first."""
    import mpmath as mp
    Q=mp.mpf(Q); alpha=mp.mpf(alpha)
    h0=1/alpha; k0=1/(2*alpha); h=mp.sqrt(Q)*h0; k=mp.sqrt(Q)*k0
    R=1+h*h-k*k; D=mp.sqrt(R*R-4*h*h); rho=2*h/(R+D); v=rho*rho
    p=2*mp.atan(mp.sqrt((1-(h+k)**2)/(1-(h-k)**2))/mp.sqrt(3)); p0=mp.pi/3
    eta12=rho*mp.fprod((1-v**m)**12 for m in range(1,9))
    P=lambda nu:mp.jtheta(nu,0,rho)**4/eta12
    logder=lambda nu:mp.jtheta(nu,p/2,rho,1)/(2*mp.jtheta(nu,p/2,rho))
    F=-P(2)*logder(1)+P(3)*logder(3)-P(4)*logder(4)
    F0=-8*mp.cot(p0/2)-4*mp.sin(p0)
    dTQ=-2*k0*k0/(D*(D+1-h*h+k*k))
    return -(F-F0)/(2*Q)+F*dTQ


def side_limit_test():
    import mpmath as mp
    mp.mp.dps=45
    for alpha in (80,320,640):
        for q in (.1,.6,1.):
            n,r=side_components(.000001,q,alpha,alpha)
            b0=side_limit(q,alpha)
            n1,r1=side_components(1,q,alpha,alpha)
            assert abs(n+r-b0)<1e-9
            assert abs(n1+r1-b0)<2e-5
        # dB in the side cell exactly integrates to the two q1 edge values,
        # since T is independent of q1. No uncancelled 1/q1 pole survives.
        pts,weights=roots_legendre(24); side=mp.mpf(0)
        for q,w in zip((pts+1)/2,weights/2):
            n,r=side_components(1,q,alpha,alpha)
            side+=2*mp.mpf(w)*(n+r-side_limit(q,alpha))
        print(f'side alpha={alpha:4}, twice integrated massive side horizontal {float(side):+.9g}')
        assert abs(side)<1e-5
if __name__=='__main__':side_limit_test()
