"""Rung 3. How many states does one link need if boosts are to hold nearly? See PROOF.md sections 4-6."""
import numpy as np
from scipy import special, optimize, integrate
rng=np.random.default_rng(3)
print("A. Theorem 5 constants. gap function g(s)-s, g(s)=s sqrt(4-s^2)")
G=lambda s:s*np.sqrt(4-s*s)-s
smax=np.sqrt((15-np.sqrt(33))/8); print(f"  max {G(smax):.5f} at s={smax:.4f}; threshold e0={G(smax)/3:.5f}")
for e in (.001,.01,.05,.1,.2,.24): print(f"  e={e}: null rotations within s1={optimize.brentq(lambda s:G(s)-3*e,0,smax):.4f} of doing nothing")
# sanity: min over B of |A^2-BAB*| is a matching of eigenvalues; must be >= g(s)-s
from itertools import permutations
worst=9
for _ in range(40000):
    d=rng.integers(1,6); s=rng.uniform(.1,1.4); a=2*np.arcsin(s/2)
    th=rng.uniform(-a,a,d); th[0]=a; z=np.exp(1j*th); A=np.abs(z[:,None]**2-z[None])
    m=min(max(A[i,p[i]] for i in range(d)) for p in permutations(range(d))); worst=min(worst,m-G(s))
print(f"  40000 random spectra: least slack of the inequality {worst:.4f} (must be >=0)")

print("B. states needed to hold a link and all its boosts to rapidity h, missing weight t^2 (truncate spins at L)")
y0,w0=np.polynomial.legendre.leggauss(16)
def tail(h,s,Lmax,nn):
    ed=np.linspace(-1,1,nn//16+1); x=((ed[1:]+ed[:-1])[:,None]/2+(ed[1]-ed[0])/2*y0).ravel(); w=np.tile(w0*(ed[1]-ed[0])/2,nn//16); nn=len(x); eta=x*h; c,sh=np.cosh(h),np.sinh(h); X=(c-np.exp(eta))/sh
    f=np.exp(-(1+s)*eta)*np.exp(eta)*w*h/sh/2
    p0,p1=np.ones(nn),X.copy(); a=[f.sum(),(f*X).sum()]
    for l in range(1,Lmax): p0,p1=p1,((2*l+1)*X*p1-l*p0)/(l+1); a.append((f*p1).sum())
    a=np.array(a); l=np.arange(Lmax+1); wl=np.concatenate([[1],np.cumprod((l[1:]-s)/(l[1:]+s))])
    return np.cumsum((2*l+1)*a*a*wl)
K=lambda k:np.minimum(1,k*k*(special.k1(k)**2-special.k0(k)**2))          # share of weight above momentum k (exact, PROOF 5)
kt={t2:optimize.brentq(lambda k:K(k)-t2,1e-6,20) for t2 in (.1,.01)}
for s in (0,.5,.9,.98):
    print(f"  blur parameter s={s} (0 = sharpest used, 1 = link can't tell observers apart); overlap at h=1: {np.sinh(s)/(s*np.sinh(1)) if s else 1/np.sinh(1):.4f}")
    for h in (2,3,4,5,6):
        cs=tail(h,s,int(9*np.exp(h)),nn=8000); tot=cs[-1]
        D=[(np.argmax(cs>=1-t2)+1)**2 for t2 in (.1,.01)]
        print(f"    h={h} sum={tot:.6f} D(t2=.1)={D[0]:>8d} D/e^2h={D[0]*np.exp(-2*h):.4f}   D(t2=.01)={D[1]:>9d} D/e^2h={D[1]*np.exp(-2*h):.4f}")
print("   large-h formula for s=0: D/e^2h = k^2/4:",{t2:round(k*k/4,4) for t2,k in kt.items()})

print("C. lower bound D >= 27/(512 pi) Lam^2 (1-e^2/2-sqrt(eta))^2, s=0 link: Lam=k0 e^h, eta=1-K(k0)")
for e in (0,.1,.3,.7,1.):
    kk=np.geomspace(1e-4,3,20000); v=27/(512*np.pi)*kk**2*np.clip(1-e*e/2-np.sqrt(1-K(kk)),0,None)**2; i=v.argmax()
    print(f"  e={e}: D >= {v[i]:.2e} e^(2h) at k0={kk[i]:.3f}")
print("D. test of the bound with one null direction: S = best average overlap any unitary boost can reach; bound S^2 <= 16 pi D/(3 Lam)")
def score(kj,Lam,na=9):
    rho=lambda k:np.where((k>=Lam)&(k<=2*Lam),1.,0); out=[]
    wj=np.gradient(np.sort(kj)); kj=np.sort(kj)
    psi=np.sqrt(rho(kj)*wj); psi/=np.linalg.norm(psi)
    for a in np.linspace(1.03,1.97,na):
        phi=np.sqrt(rho(a*kj)*wj); phi/=np.linalg.norm(phi)
        chi=np.sinc((kj[None]-a*kj[:,None])/2/np.pi)**2
        out.append(np.linalg.norm(phi[:,None]*psi[None]*chi,'nuc'))
    return np.sqrt(np.mean(np.square(out)))
for Lam in (100,400,1600):
    for D in (25,50,100,200,400,800):
        if D>1.5*Lam: continue
        g=np.linspace(Lam/2,2*Lam,D); gg=np.geomspace(Lam/2,2*Lam,D); r=rng.uniform(Lam/2,2*Lam,D)
        S=[score(q,Lam) for q in (g,gg,r)]
        print(f"  Lam={Lam} D={D}: S even {S[0]:.3f} log-spaced {S[1]:.3f} random {S[2]:.3f}; bound {min(1,np.sqrt(16*np.pi*D/3/Lam)):.3f}")
