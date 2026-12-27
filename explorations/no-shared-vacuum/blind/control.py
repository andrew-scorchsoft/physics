"""Control: a rule that uses a preferred frame (Delta=1 only for causal pairs less than 2 apart in time) should level off.
Also the spread over points of W(x,x) in the minimising state, for the link rule."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.linalg import eigh
from growth_lib import diamond
def diag(D,N,rule,seed):
    P=diamond(D,N,np.random.default_rng(seed)); P=P[np.argsort(P[:,0])]
    dt=P[None,:,0]-P[:,None,0]; r2=sum((P[None,:,i]-P[:,None,i])**2 for i in range(1,D))
    C=((dt>0)&(dt*dt>r2)).astype(np.float32)
    A=np.asarray(C*((C@C)<.5) if rule=="link" else C*(dt<2),float); A=A-A.T
    e,V=eigh(-A@A); return .5*(V*V)@np.sqrt(np.maximum(e,0))   # diagonal of (i Delta)_+
for D in (2,4):
    for rule in ("link","framed"):
        for N in (500,1000,2000,4000):
            d=diag(D,N,rule,N)
            print(D,rule,N,"mean %.3f"%d.mean()," 5/50/95%% points: %.3f %.3f %.3f"%tuple(np.percentile(d,[5,50,95])),flush=True)
