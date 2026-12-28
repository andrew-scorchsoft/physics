"""D=2 massive rule: the sum over chains (Johnston) against its average (1/2)J0(m tau). How do the entries spread with proper time?"""
import numpy as np,scipy.linalg as sl
from scipy.special import j0
from webs import *
rng=np.random.default_rng(7); m=.5
for N in (1000,2000,4000):
    acc=[]
    for r in range(4000//N*2):
        p,T=sprinkle(2,N,rng); C,s=order(p); C=C.astype(float)
        K=sl.solve_triangular((np.eye(N)+m*m/2*C).T,(.5*C).T,lower=True).T
        K32=rule('mass0.5',C.astype(np.float32),s,2); iu=C>0; tau=np.sqrt(np.maximum(s,0)); err=abs(K-K32)[iu].max()
        acc.append([[ (K[iu&(tau>=a)&(tau<b)]**2).mean()**.5,(K-.5*j0(m*tau))[iu&(tau>=a)&(tau<b)].std(),((.5*j0(m*tau))[iu&(tau>=a)&(tau<b)]**2).mean()**.5] for a,b in ((0,2),(4,6),(9,11),(18,22),(28,32))])
        D=K-K.T; J=.5*C*j0(m*tau); J=J-J.T
        acc[-1].append([sl.svdvals(D).sum()/2/N,sl.svdvals(J).sum()/2/N,err])
    a=np.mean(acc,0); print(f"N={N} T={T:.1f} (rms entry, spread about average, rms average) in tau bands 0-2,4-6,9-11,18-22,28-32:\n",np.round(a[:5],3),f"\n  m(T): chains {a[5,0]:.4f}  average rule {a[5,1]:.4f}; largest single-precision error {a[5,2]:.1e}",flush=True)
