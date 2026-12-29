"""D259 like pairs: two mirror-image bodies on a common spin axis in reflection-positive media.
Prediction: E(parallel) <= E(antiparallel). Einstein gravity has the opposite sign (+2 G S^2/r^3 for parallel).
1 nonlinear 'flipping' medium of BREAK.md, full minimisation over sigma and A (not second order in spin)
2 random small classical chains: exact partition sums, random interactions
3 curl coupling (BREAK 1d): the operator is not even under the reflection, so the theorem does not apply and the sign can flip"""
import numpy as np
rng=np.random.default_rng(2591)
n=40; k=2*np.pi*np.fft.fftfreq(n); K=np.meshgrid(k,k,k,indexing='ij')
lap=sum(2-2*np.cos(q) for q in K); inv=np.where(lap==0,0,1/np.where(lap==0,1,lap))
x=np.arange(n)-(n-1)/2; X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
F,IF=np.fft.fftn,lambda q:np.fft.ifftn(q).real
lam,delta=2.0,0.10
def ball(z0,R,w=0.5):
    r=np.sqrt(X**2+Y**2+(Z-z0)**2); return 0.5*(1-np.tanh((r-R)/w))
def solve(eps,Om,signs,z0,R):
    a,b=ball(-z0,R),ball(z0,R); rho=a+b; om=Om*(signs[0]*a+signs[1]*b); J=(-Y*om,X*om)
    best=np.inf
    for s in (np.ones_like(rho),1-2*rho):
        for _ in range(300):
            A=[IF(inv*F(s*j)) for j in J]
            f=-lam*s*(s*s-1)+delta-eps*rho+sum(p*q for p,q in zip(A,J))+2*lam*s
            s=IF(F(s+f)/(1+lap+2*lam))
        E=0.5*(s*IF(lap*F(s))).sum()+(lam/4*(s*s-1)**2-delta*s+eps*rho*s).sum()-0.5*sum((s*j*IF(inv*F(s*j))).sum() for j in J)
        best=min(best,E)
    return best
print("1. E(parallel)-E(antiparallel), flipping medium")
for eps,R,z0,Om in ((0.8,5,8,0.02),(0.8,2,8,0.05),(0.8,5,7,0.05)):
    d=solve(eps,Om,(1,1),z0,R)-solve(eps,Om,(1,-1),z0,R); print(f"   eps={eps} R={R} half-separation={z0} spin={Om}: {d:+.3e}"); assert d<0
print("2. random reflection-positive chains")
worst=-np.inf
for _ in range(2000):
    m=6; W=rng.normal(size=(m,m))*2; V=rng.normal(size=m)      # half-system: states of outer site a and inner site c
    B=rng.normal(size=(m,3)); T=np.exp(B@B.T)                   # coupling across the mirror, positive form
    J=rng.normal(size=m)*2; O=rng.normal(size=(m,m))            # T00-type source common, spin source +-J
    half=lambda s:np.exp(W+V[:,None]+s*J[:,None]*O).sum(0)
    F_=lambda s,t:-np.log(half(s)@T@half(t))
    worst=max(worst,0.5*(F_(1,1)+F_(-1,-1))-F_(1,-1))
print("   largest violation of F(+-) >= [F(++)+F(--)]/2 :",worst); assert worst<1e-10
print("3. curl coupling, gapped field: E(parallel)-E(antiparallel)")
for m in (0.1,0.3):
    a,b=ball(-9,4),ball(9,4); e=[]
    for t in (1,-1):
        om=a+t*b; J=(-Y*om,X*om); JK=[F(j) for j in J]
        s2=sum(abs(q)**2 for q in JK); e.append(-0.5*(s2*lap/(lap+m*m)).sum()/n**3)
    print(f"   m={m}: {e[0]-e[1]:+.3e}  (positive = Einstein sign)")
