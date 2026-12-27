"""2D, density 1. One mass (m^2 = 1), three recipes with exactly the same average (1/2)J0(tau):
part m0^2 sits in the count kernel k(n) = (1/2) L_n(m0^2/2), the rest d = 1-m0^2 is added by repeated insertion."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import j0
N=3000; NS=16; bins=[6,12,24,40,60]; D=[0,.1,.25,.5,1.]; out={d:[] for d in D}; mean={d:[] for d in D}
for seed in range(NS):
    r=np.random.default_rng(50+seed); n=r.poisson(N); u=np.sort(np.r_[0,r.random(n)*N**.5]); v=np.r_[0,r.random(n)*N**.5]
    f=((v[:,None]>v[None])&(u[:,None]>u[None])).astype(np.float32); c=np.rint(f@f).astype(int); tau=np.sqrt(2*u*v); e0=np.zeros(n+1); e0[0]=1
    for d in D:
        x=(1-d)/2; l=np.ones(c.max()+2); l[1]=1-x
        for k in range(1,len(l)-1): l[k+1]=((2*k+1-x)*l[k]-k*l[k-1])/(k+1)
        K=.5*l[c]*f
        s=K[:,0] if d==0 else (e0-solve_triangular(np.eye(n+1)+d*K,e0,lower=True))/d
        q=[(tau>.9*b)&(tau<1.1*b) for b in bins]; out[d].append([(s[i]**2).mean() for i in q]); mean[d].append([((s-j0(tau)/2)[i]).mean() for i in q])
print("rms of G; same average for every row. tau =",bins)
t=np.array(bins); print("average alone  ",*[f"{np.sqrt(np.mean(j0(np.linspace(.9*b,1.1*b,400))**2))/2:.3e}      " for b in bins])
for d in D:
    a=np.array(out[d]); m=a.mean(0); print(f"inserted {d:4.2f}  ",*[f"{x**.5:.3e}({50*y/x/NS**.5:.0f}%)" for x,y in zip(m,a.std(0))],"  mean minus theory",*[f"{x:.1e}" for x in np.mean(mean[d],0)])
