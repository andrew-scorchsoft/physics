"""2D: exp(L) (2604.24812) against inverted (resolvent) forms from the same order, started from one element."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import k0,j0
from scipy.optimize import brentq
N=8000; T=np.sqrt(2*N); bins=[3,6,12,24,48,80,110]; out={}
for seed in range(6):
    r=np.random.default_rng(seed); n=r.poisson(N); u=np.sort(np.r_[0,r.random(n)*np.sqrt(N)]); v=np.r_[0,r.random(n)*np.sqrt(N)]
    A=(v[:,None]>v[None])&(u[:,None]>u[None]); f=A.astype(np.float32); L=A&(f@f<.5); L=L.astype(np.float32); tau=np.sqrt(2*u*v)
    def series(M,c,kmax=400):
        x=np.zeros(n+1); x[0]=1; s=x.copy(); M=M.astype(np.float64)
        for k in range(1,kmax):
            x=c(k)*(M@x); s+=x
            if abs(x).max()<1e-14*abs(s[1:]).max(): break
        return s
    for nm,M,c in (("exp(L)",L,lambda k:1/k),("exp(-L)",L,lambda k:-1/k)):
        s=series(M,c); out.setdefault(nm,[]).append([(s[(tau>.8*b)&(tau<1.15*b)].mean(),(s[(tau>.8*b)&(tau<1.15*b)]**2).mean()) for b in bins])
    for m in (.5,1.):    # Johnston's 2D massive sum over chains, solved forwards (the alternating series loses all digits)
        A=np.eye(n+1)+m*m/2*f; e=np.zeros(n+1); e[0]=1; s=solve_triangular(A,e,lower=True); nm=f"massive 2D m={m}"
        out.setdefault(nm,[]).append([(s[(tau>.8*b)&(tau<1.15*b)].mean(),(s[(tau>.8*b)&(tau<1.15*b)]**2).mean()) for b in bins])
t=np.linspace(1e-3,3000,3000001)
for m in (.5,1.): print("predicted 2D massive rms rate, m =",m,":",brentq(lambda s:np.sum(2*t*k0(s*t)*m**4/4*j0(m*t)**2)*1e-3-1,1e-2,3)/2)
for nm,x in out.items():
    x=np.array(x).mean(0); print(nm); [print(f"  tau {b:4d} mean {m:10.3e} rms {s**.5:.3e}") for b,(m,s) in zip(bins,x)]
