"""Order-by-order test near the identity for real forms (V=Vbar) : at each odd order k is P_k(T0) in the span of
products of P_j(V), total degree k (P_j(V)=tr_V X^j)?  T0=(2,1)F+(1,2)Fbar.  Linear algebra mod p at random X.
(Necessary for E to be a restriction; the coefficient at order 7 is tied to N, others are free, so we test each order separately.)"""
from core import *
from flint import nmod_mat
p=2147483629
def parts(k,m=None,mn=2):
    if m is None: m=k
    if k==0: yield (); return
    for j in range(min(k,m),mn-1,-1):
        for r in parts(k-j,j,mn): yield (j,)+r
def test(W,K,extra=None,seed=1):
    V=np.array(lor(1,0,W)+lor(0,1,neg(W))+(extra or []),dtype=object); T=np.array(lor(1,0,FAM)+lor(0,1,neg(FAM)),dtype=object)
    rng=np.random.default_rng(seed)
    out=[]
    for k in range(3,K+1,2):
        L=[q for q in parts(k)]
        npt=len(L)+10
        X=rng.integers(1,p-1,size=(npt,6)).astype(object)
        A=(X@V.T)%p; B=(X@T.T)%p
        def pw(M,k):
            r=np.ones(M.shape,dtype=object)
            for _ in range(k): r=r*M%p
            return r.sum(1)%p
        PV={j:pw(A,j) for j in range(2,k+1)}; tT=pw(B,k)
        rows=[]
        for q in L:
            r=np.ones(npt,dtype=object)
            for j in q: r=r*PV[j]%p
            rows.append(r)
        fl=[int(x) for r in rows for x in r]
        r0=nmod_mat(len(rows),npt,fl,p).rank(); r1=nmod_mat(len(rows)+1,npt,fl+[int(x) for x in tT],p).rank()
        out.append((k,len(L),r0,'ok' if r0==r1 else 'NO'))
    return out
if __name__=="__main__":
    s=sm(1,1,0)
    print("10+1+1",test(F10+s+s,17)); print("5+10+1",test(F5+F10+s,17)); print("5",test(F5,11)); print("5+10",test(F5+F10,11)); print("F",test(FAM,11))
