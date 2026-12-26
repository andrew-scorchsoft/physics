"""Classical value of C(n,m) by alternating best response from random / fixed-state starts. No use of the proof's formulae: scores are sums over M of 1[same signs on M]."""
import numpy as np, sys, scipy.sparse as sp
from stab import *
def build(n,m):
    L=isotropic(n,n); Ms=isotropic(n,m); ch=[characters(S,n) for S in L]; d=2**n
    gM=[gens(M) for M in Ms]
    # row index = (M, sign pattern on generators), col = (x, outcome)
    r=[];c=[]; deg=np.zeros(len(Ms),int); 
    bygen={}
    for xi,S in enumerate(L):
        for mi,M in enumerate(Ms):
            if M<=S:
                deg[mi]+=1
                for a in range(d):
                    k=sum((ch[xi][a][p]<0)<<i for i,p in enumerate(gM[mi])); r.append(mi*2**m+k); c.append(xi*d+a)
    assert len(set(deg))==1
    A=sp.csr_matrix((np.ones(len(r)),(r,c)),shape=(len(Ms)*2**m,len(L)*d))
    return A,len(Ms)*deg[0]**2,len(L),d,(L,Ms,ch,gM,deg[0])
def search(A,norm,B,d,T,rng,sgnerr=None):
    best=0
    for t in range(T):
        a=rng.integers(d,size=B)
        if t%2: # noisy fixed-state-like start: best answer against a random strategy concentrated on few bases
            w=np.zeros(B*d); i=rng.integers(B); w[i*d+rng.integers(d)]=1; s=(A.T@(A@w)).reshape(B,d)+1e-6*rng.random((B,d)); a=s.argmax(1)
        old=-1
        while True:
            v=np.zeros(B*d); v[a+d*np.arange(B)]=1
            s=np.rint((A.T@(A@v))).reshape(B,d); a=(s+1e-3*rng.random((B,d))).argmax(1); val=s.max(1).sum()/norm
            if val<=old+1e-12: break
            old=val
        best=max(best,val)
    return best
if __name__=='__main__':
    rng=np.random.default_rng(3); epsmax={1:1,2:111/135,3:10647/14175,4:None}
    s15=15**.5
    for n,m,T in [(2,1,400),(2,2,20),(3,1,600),(3,2,600),(3,3,5),(4,1,30),(4,2,30),(4,3,30)]:
        A,norm,B,d,_=build(n,m); N=n-m+1; D=2**N
        e=min(1,s15*D**-.5*(D+1)/(D-1)); val=search(A,norm,B,d,T,rng)
        E=epsmax[N]; print(f'C({n},{m}) best found {val:.6f}  omega(n,m)={2**-m+(1-2**-m)*e:.4f}  bound with true eps_N: {2**-m+(1-2**-m)*E if E else float("nan"):.6f}',flush=True)
