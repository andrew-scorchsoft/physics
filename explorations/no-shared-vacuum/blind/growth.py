"""Smallest possible mean of W(x,x) in a region, (1/2N) tr|Delta|, at density 1, as the region grows.
Also the Hoelder lower bound (1/2N) (tr D^2)^1.5/(tr D^4)^.5, which uses no eigenvalues."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.special import j0
from scipy.linalg import eigvalsh
from growth_lib import diamond
rng=np.random.default_rng(7)
def run(D,N,rule):
    P=diamond(D,N,rng)
    n=len(P); P=P[np.argsort(P[:,0])]
    dt=P[None,:,0]-P[:,None,0]; r2=sum((P[None,:,i]-P[:,None,i])**2 for i in range(1,D)); s=dt*dt-r2
    C=((dt>0)&(s>0)).astype(np.float32)
    if rule=="link": A=C*((C@C)<.5)
    elif rule=="causal": A=C/2
    else: A=C*j0(np.sqrt(np.maximum(s,0)))/2       # massive field, m=1, two dimensions
    A=np.asarray(A,float); A=A-A.T; S=-A@A
    ev=np.sqrt(np.maximum(eigvalsh(S),0)); t2=np.trace(S); t4=(S*S).sum()
    return ev.sum()/2/n, t2**1.5/t4**.5/2/n, t2/n
for D,rule in [(2,"link"),(2,"causal"),(2,"massive"),(3,"link"),(4,"link")]:
    print(f"D={D} {rule}:  N | min mean W(x,x) | Hoelder lower bound | mean sum_y Delta^2",flush=True)
    for N in (125,250,500,1000,2000,4000):
        k=max(1,min(8,2000//N)); R=np.array([run(D,N,rule) for _ in range(k)])
        print(f"  {N:5d}  {R[:,0].mean():.4f} +- {R[:,0].std()/max(1,k-1)**.5:.4f}  {R[:,1].mean():.4f}  {R[:,2].mean():.3f}",flush=True)
