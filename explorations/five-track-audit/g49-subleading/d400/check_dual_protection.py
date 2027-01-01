"""D400 resolvent orbit: independent transform and uniformity controls.

No quantum D3 completion is simulated. The infinite-measure and prime limits
are established by analytical bounds in DUAL-PROTECTION; finite sums check
the constants, not the limiting quantifier.
"""
import math
import numpy as np
import sympy as sp
from scipy.special import kve, gamma
from scipy.integrate import quad


def sieve(n):
    mu=np.ones(n+1,dtype=int)
    phi=np.arange(n+1,dtype=int)
    isprime=np.ones(n+1,dtype=bool)
    isprime[:2]=False
    for p in range(2,n+1):
        if not isprime[p]:
            continue
        isprime[p*p::p]=False
        mu[p::p]*=-1
        if p*p<=n:
            mu[p*p::p*p]=0
        phi[p::p]-=phi[p::p]//p
    mu[0]=0
    return mu,phi


def norm_kernel(r,k,q,m,y):
    """I exp(a y)/(D q^-2r), stable even at x >> 710."""
    a=2*math.pi*k
    v=np.asarray(m,dtype=float)/np.asarray(q,dtype=float)**2
    s=np.sqrt(1+v/y)
    b=y*s
    db=v/(s+1)
    B=np.sqrt(2*a*b/math.pi)*kve(r-.5,a*b)
    return s**(-r)*np.exp(-a*db)*B


def coeffs(r,k,q,m):
    a=2*math.pi*k
    v=np.asarray(m,dtype=float)/np.asarray(q,dtype=float)**2
    leading=np.exp(-a*v/2)
    first=leading*(-r*v/2+a*v*v/8+r*(r-1)/(2*a))
    return leading,first


def direct_transform():
    for r in [1,1.5,2,2.7]:
        for y,q,M in [(.3,2,.7),(.9,1,1.3)]:
            k=1
            a=2*math.pi*k
            b=math.sqrt(y*y+M*y/q**2)
            num=2*(y/q**2)**r*quad(
                lambda t:(t*t+b*b)**(-r),0,np.inf,
                weight="cos",wvar=a,epsabs=1e-10)[0]
            D=math.pi*(a/2)**(r-1)/gamma(r)
            exact=D*q**(-2*r)*math.exp(-a*y)*norm_kernel(r,k,q,M,y)
            assert math.isclose(num,exact,rel_tol=1e-8,abs_tol=1e-11),(r,y,num,exact)
    print("direct Fourier integrals vs scaled Bessel: pass")


def joint_mass_sum(mu):
    q=np.arange(1,201,dtype=float)[:,None]
    # infinite total mass model σ=Σ_(n≥1) δ_(n²), with finite weighted
    # moment Σ(1+n²)^(-1). Here a finite cut simultaneously probes q, M.
    m=(np.arange(1,1001,dtype=float)**2)[None,:]
    r=2;k=1
    w=mu[1:201,None]*q**(-2*r)
    lead,first=coeffs(r,k,q,m)
    L=float((w*lead).sum()); C=float((w*first).sum())
    prev=None
    for y in [128.,512.,2048.]:
        A=float((w*norm_kernel(r,k,q,m,y)).sum())
        rem=abs((A-L)*y-C)
        if prev is not None:
            assert rem<prev*.35,(y,rem,prev)
        prev=rem
        print(f"infinite-measure model cut y={y:g}: L={L:.12g} C={C:.12g}, scaled remainder={rem:.3g}")
    # For fixed M, q tail and uniform suppression extend to infinite M
    # by the estimate in the text. Numerically exercise u=M/q² >> y.
    for r in [1,1.5,2.7]:
        q0=1;k=1
        Q=np.geomspace(.001,1e7,1000)
        for y0 in [4.,32.,256.]:
            lead,first=coeffs(r,k,q0,Q)
            scaled=y0**2*(1+Q)**2*np.abs(norm_kernel(r,k,q0,Q,y0)-lead-first/y0)
            assert float(np.max(scaled))<5.0,(r,y0,scaled.max())
    print("large positive offset tail and first integer correction: pass")


def ramanujan(mu):
    N=len(mu)-1
    q=np.arange(1,N+1,dtype=float)
    # exact divisor formula, with numerical tail smaller than rigorous sigma1/N
    for k in [1,2,4,12]:
        c=np.zeros(N+1,dtype=int)
        for d in range(1,k+1):
            if k%d==0:
                c[d::d]+=d*mu[1:N//d+1]
        S=float(np.sum(c[1:]/q**2))
        sigma=sum(1/d for d in sp.divisors(k))
        exact=sigma/float(sp.zeta(2))
        bound=float(sp.divisor_sigma(k,1))/N
        assert abs(S-exact)<bound+1e-13,(k,S,exact,bound)
        print("charge",k,"leading normalisation",math.pi*exact)
    # Prime formula avoids huge Ramanujan-sum tails.
    q2=q*q
    atom=.7; masses=[.2,2.]; weights=[.15,.15]
    target=atom/float(sp.zeta(2))
    for p in [101,1009,10007,100003]:
        assert sp.isprime(p)
        L1=atom+sum(w*np.exp(-math.pi*p*m/q2) for m,w in zip(masses,weights))
        L2=atom+sum(w*np.exp(-math.pi*m/(p*q2)) for m,w in zip(masses,weights))
        v=float(np.sum(mu[1:]*L1/q2)+np.sum(mu[1:]*L2/q2)/p)
        # split at R to bound residual (including finite truncation).
        R=max(1,int(p**.25))
        b=(1-atom)*(float(sp.zeta(2))*math.exp(-math.pi*p*min(masses)/R**2)+1/R)
        b+=float(sp.zeta(2))/p+atom/N
        assert abs(v-target)<b+1e-12,(p,v,target,b)
        print(f"prime {p}: {v:.9g} target {target:.9g}, analytic error cap {b:.4g}")
    A=2*sp.pi**5/3
    assert sp.simplify(A*sp.pi/sp.zeta(2)-4*sp.pi**4)==0
    assert sp.simplify((-3/sp.pi)*A+2*sp.pi**4)==0
    print("primitive E1 absolute SWY slope, charged divisor sum and neutral log: pass")


def neutral_controls(phi):
    q=np.arange(1,len(phi),dtype=float)
    w=math.pi*phi[1:]/q**2
    L=math.pi/3.; c=.4
    # stable difference in q rows, including huge y.
    def qrow(v):
        s=np.sqrt(1+v)
        return -(v/(1+s)/s)
    def gapped_remainder(y):
        return .15/(.2+1/y)+.15/(2+1/y)+sum(
            float(np.sum(w*weight*qrow(M/(q*q*y)))) for M,weight in [(.2,.15),(2,.15)])
    def gapless_remainder(y):
        # additional uniform positive density on [0,L]:
        v=L/(q*q*y)
        s=np.sqrt(1+v)
        integral=-L*v/(1+s)**2
        return c*math.log1p(L*y)-(3/math.pi)*c*L*math.log(y)+float(np.sum(w*c*integral))
    target=.15/.2+.15/2
    for y in [1e3,1e5,1e7]:
        g=gapped_remainder(y)
        h=gapless_remainder(y)
        assert abs(g-target)<20/y
        assert abs(h-c*math.log(L))<20/y
        print(f"neutral y={y:g} gapped finite part={g:.9g}, gapless log-cancelling remainder={h:.9g}")
    assert sp.simplify(1-3*(sp.pi/3)/sp.pi)==0
    print("neutral logarithm identifies total mass only with inverse massive moment: pass")


def disk():
    n=np.arange(1,20001,2,dtype=float)
    w=8/(math.pi**2*n*n)
    assert abs(float(np.sum(w/n**2))-math.pi**2/12)<1e-10
    for u,z in [(.3,.7),(3.,.4),(20.,.2)]:
        a=math.sqrt(u*z)
        direct=(1-math.tanh(math.pi*a/2)/(math.pi*a/2))/z
        resolvent=float(np.sum(w/n**2/(1/u+z/n**2)))
        assert math.isclose(direct,resolvent,rel_tol=1e-10)
        massive_inverse_moment=float(np.sum(w/n**2/(z/n**2)))
        assert math.isclose(massive_inverse_moment,1/z,rel_tol=3e-5)
    assert sp.simplify(8*sp.pi**3*(sp.pi**2/12)-2*sp.pi**5/3)==0
    # Exact symbolic moments by odd zeta sum.
    j=1
    assert sp.simplify(8/sp.pi**2*(1-sp.Rational(1,2)**(2*j+2))*sp.zeta(2*j+2)-sp.pi**2/12)==0
    print("actual forward tree resolvent and physical p8 conversion: pass")


if __name__=="__main__":
    mu,phi=sieve(40000)
    direct_transform()
    joint_mass_sum(mu)
    ramanujan(mu)
    neutral_controls(phi)
    disk()
