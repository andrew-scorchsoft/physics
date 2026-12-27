"""Check Lemma 2 (the count): for any occupation n(k) >= 0 and any normalised packet h with momenta in p_z >= 0,
 int dR int_0^{eta_max} |S| sinh^{d-1} cosh deta  nu(R B_eta h)  <=  (2 pi)^d <E^-d>_h * density.
This is the same as F(k) <= 2 E_k (2 pi)^d <E^-d>_h for every k, where F(k) = weighted sum of |h|^2 over the family.
F depends on |k| only, so testing F at every k covers every n(k), however spiky or framed.
Direct method: histogram boosted samples (no use of the formula in the proof). Also the energy version."""
import numpy as np
rng=np.random.default_rng(0)
from math import gamma,pi
def S(d): return 2*pi**(d/2)/gamma(d/2) if d>1 else 1.0
def packet(d,m,kind,N):
    # samples of q from dmu |h|^2 (any positive density is allowed; choose a few shapes)
    if kind=="ball":   # uniform in a small ball centred at p_z=1
        u=rng.normal(size=(N,d));u/=np.linalg.norm(u,axis=1)[:,None];q=.5*u*rng.random(N)[:,None]**(1/d);q[:,0]+=1
    if kind=="slow":   # half ball at rest, p_z>0
        u=rng.normal(size=(N,d));u/=np.linalg.norm(u,axis=1)[:,None];q=.3*u*rng.random(N)[:,None]**(1/d);q[:,0]=abs(q[:,0])+1e-9
        if m==0: q*=1; q[:,0]+=.05
    if kind=="side":   # nearly sideways to the boost
        q=np.zeros((N,d));q[:,0]=.05+.1*rng.random(N)
        if d>1: q[:,1]=1+.3*rng.random(N)
    return q
print("largest F(k) / bound over all bins of |k|;   mean F over bins; 'uniform' = check with n(k)=1 up to K")
print(" d  m  packet   max F/bound   energy version max   density floor/true for n = 1 inside |k|<K")
N=4_000_000
for d in (1,2,3):
    for m in (1.,0.):
        for kind in ("ball","slow","side"):
            q=packet(d,m,kind,N);Eq=np.sqrt((q**2).sum(1)+m*m)
            emax=5.; eta=emax*rng.random(N)
            w=S(d)*np.sinh(eta)**(d-1)*np.cosh(eta)*emax/N
            kz=q[:,0]*np.cosh(eta)+Eq*np.sinh(eta); E=Eq*np.cosh(eta)+q[:,0]*np.sinh(eta); k=np.sqrt(np.maximum(E*E-m*m,0))
            b=np.geomspace(.05,60,60); H,_=np.histogram(k,b,weights=w); c,_=np.histogram(k,b)
            H2,_=np.histogram(k,b,weights=w*np.cosh(eta))
            # int dmu F over a shell = H, so F = H / mu(shell), mu(shell)=int |S| k^{d-1}dk/((2pi)^d 2E); d=1: k>0 only
            mid=[(np.linspace(x,y,200)) for x,y in zip(b[:-1],b[1:])]
            mu=np.array([np.trapezoid(S(d)*z**(d-1)/((2*pi)**d*2*np.sqrt(z*z+m*m)),z) for z in mid])
            Em=np.sqrt(b[1:]**2+m*m); ok=c>2000
            r=(H/mu/(2*Em*(2*pi)**d*np.mean(Eq**-float(d))))[ok]; r2=(H2/mu/(2*Em**2*(2*pi)**d*np.mean(Eq**-float(d+1))))[ok]
            # test on n=1 for |k|<K: floor with all boosts whose image stays inside K
            K=20.; G=np.cosh(max(e for e in np.linspace(0,emax,400) if (np.sqrt(((Eq*np.cosh(e)+q[:,0]*np.sinh(e)).max())**2-m*m))<K))
            B=pi**(d/2)/gamma(d/2+1) if d>1 else 1.
            fl=B*(G*G-1)**(d/2)/((2*pi)**d*np.mean(Eq**-float(d))); tr=(pi**(d/2)/gamma(d/2+1) if d>1 else 1.)*K**d/(2*pi)**d
            print(f" {d}  {m:.0f}  {kind:6s}  {r.max():.4f}       {r2.max():.4f}       {fl/tr:.3f}")
