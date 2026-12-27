"""2D, density 1: K = C(exp L - 1), C = e^gamma/2, mass by repeated insertion. The theory says growth vanishes only at m^2 C = 1."""
import numpy as np
from scipy.linalg import solve_triangular
C=np.exp(.5772156649)/2; N=5000; NS=12; bins=[6,12,24,40,60,80]
ms=[.5,.7,1.,C**-.5,1.1,1.2,1.5]; out={m:[] for m in ms}; chk=0
for seed in range(NS):
    r=np.random.default_rng(900+seed); n=r.poisson(N); u=np.sort(np.r_[0,r.random(n)*N**.5]); v=np.r_[0,r.random(n)*N**.5]
    f=((v[:,None]>v[None])&(u[:,None]>u[None])).astype(np.float32); L=(f*((f@f)<.5)).astype(float); tau=np.sqrt(2*u*v)
    X=L/64; E=X.copy(); P=X.copy()
    for k in range(2,14): P=P@X/k; E+=P
    for _ in range(6): E=2*E+E@E
    e0=np.zeros(n+1); e0[0]=1; I=np.eye(n+1)
    for m in ms:
        s=(e0-solve_triangular(I+m*m*C*E,e0,lower=True))/m**2
        if m==C**-.5:      # should equal C(1-exp(-L))
            x=e0.copy(); t=np.zeros(n+1)
            for k in range(1,80): x=-(L@x)/k; t-=x
            chk=max(chk,abs(t*C-s).max())
        out[m].append([(s[(tau>.9*b)&(tau<1.1*b)]**2).mean() for b in bins])
print("check G(m*) = C(1-exp(-L)): max difference",chk)
print("rms of G.  tau",bins)
for m in ms:
    x=np.array(out[m]); a=x.mean(0); e=x.std(0)/NS**.5/2/a
    print(f"m={m:.4f} m2C={m*m*C:.3f}",*[f"{q**.5:.3e}({100*w:.0f}%)" for q,w in zip(a,e)])
