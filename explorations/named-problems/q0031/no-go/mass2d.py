"""2D massive field from one element: exact mean square for chain sums (nothing fitted) against sprinklings,
and the same mass added to the exp(L) propagator of 2604.24812, K0 = e^gamma/2 (exp L - 1)."""
import numpy as np
from mpmath import mp,mpf,factorial
from scipy.linalg import solve_triangular
mp.dps=80
def S2(m,M=260):   # w=tau^2/2; w^i/i!^2 convolves to w^(i+j+1)/(i+j+1)!^2, so S=r^2+r^2*S becomes S=R/(1-R)
    c=[(-1)**k*mpf(m*m/2)**k/factorial(k)**2 for k in range(M)]
    R=[mpf(0)]+[mpf(m)**4/4*sum(c[i]*c[k-i] for i in range(k+1))*factorial(k)**2 for k in range(M-1)]
    S=[mpf(0)]*M
    for k in range(1,M): S[k]=R[k]+sum(R[i]*S[k-i] for i in range(1,k))
    co=[S[k+1]/factorial(k)**2 for k in range(M-1)]
    return lambda w:float(mp.polyval(co[::-1],mpf(float(w))))
bins=[6,12,24,40,60]; N=2600; res={}
for seed in range(24):
    r=np.random.default_rng(100+seed); n=r.poisson(N); u=np.sort(np.r_[0,r.random(n)*N**.5]); v=np.r_[0,r.random(n)*N**.5]
    A=(v[:,None]>v[None])&(u[:,None]>u[None]); f=A.astype(float); L=(A&(f@f<.5)).astype(float); tau=np.sqrt(2*u*v)
    X=L/64; E=X.copy(); P=X.copy()           # exp(L)-1 by doubling
    for k in range(2,14): P=P@X/k; E+=P
    for _ in range(6): E=2*E+E@E
    e0=np.zeros(n+1); e0[0]=1
    for m in (.5,.7,1.):
        for nm,K in (("chains",f/2),("exp(L)",np.exp(.5772156649)/2*E)):
            s=solve_triangular(np.eye(n+1)+m*m*K,e0,lower=True); q=[(tau>.9*b)&(tau<1.1*b) for b in bins]
            res.setdefault((nm,m),[]).append([(s[i]**2).mean() for i in q])
for (nm,m),x in sorted(res.items()):
    x=np.array(x); F=S2(m) if nm=="chains" else None; print(nm,"m =",m)
    for i,b in enumerate(bins):
        w=np.linspace(.9*b,1.1*b,41); th=(np.average([F(t*t/2) for t in w],weights=w*np.log(2*N/w**2)))**.5 if F else np.nan
        a=x[:,i].mean(); print(f"  tau {b:3d} rms {a**.5:.4e} +- {x[:,i].std()/24**.5/2/a**.5:.0e}  theory {th:.4e}")
