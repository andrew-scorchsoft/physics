"""F3 per-pattern check: demand mismatch = e(M), with e(M) an arbitrary sign pattern per M (worse than any Pauli error); also accept-set value for t=1."""
import numpy as np, scipy.sparse as sp
from game import build
from stab import *
rng=np.random.default_rng(9)
def climb(A,F,norm,B,d,T):
    best=0
    for t in range(T):
        a=rng.integers(d,size=B); old=-1
        while True:
            v=np.zeros(B*d); v[a+d*np.arange(B)]=1; sb=(A.T@(F@(A@v))).reshape(B,d); b=sb.argmax(1)
            v=np.zeros(B*d); v[b+d*np.arange(B)]=1; sa=(A.T@(F.T@(A@v))).reshape(B,d); a=sa.argmax(1); val=sa.max(1).sum()/norm
            if val<=old+1e-12: break
            old=val
        best=max(best,val)
    return best
for n,m,ref in [(2,1,.911111),(3,2,.866667),(4,3,.844444)]:
    A,norm,B,d,(L,Ms,ch,gM,_)=build(n,m); K=2**m; R=len(Ms)*K; base=np.arange(R)//K*K; k=np.arange(R)%K
    vals=[]
    for t in range(8):
        e=np.repeat(rng.integers(K,size=len(Ms)),K); F=sp.csr_matrix((np.ones(R),(np.arange(R),base+(k^e))),shape=(R,R)); vals.append(climb(A,F,norm,B,d,15))
    errs=[0]+[(x<<i)|(z<<(n+i)) for i in range(n) for x,z in((0,1),(1,0),(1,1))]
    F=sp.csr_matrix((R,R))
    for E in errs:
        e=np.repeat([sum(symp(E,p,n)<<i for i,p in enumerate(g)) for g in gM],K); F=F+sp.csr_matrix((np.ones(R),(np.arange(R),base+(k^e))),shape=(R,R))
    F.data=np.minimum(F.data,1); print((n,m),'arbitrary e(M): best',max(vals),'<= per-pattern bound',ref,'| accept-set t=1 classical',climb(A,F,norm,B,d,15),'K_1=',len(errs),flush=True)
