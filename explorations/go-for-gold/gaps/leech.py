"""Leech lattice, Conway group generators, and one representative (integer matrix on a lattice basis) for each of the 42 shapes. Writes reps.npz to argv[1]."""
import numpy as np, random, sys, os
from math import gcd
from shapes import shapes, name
random.seed(3)
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../scouts/strings/co0_scan.py')).read().split("def phi(n)")[0])
gensL=[2*np.array(c) for c in code if sum(c)==8]
v=np.ones(24,int);v[0]=-3;gensL.append(v)
for i in range(1,24):
    for s in(1,-1):
        w=np.zeros(24,int);w[0]=4;w[i]=s*4;gensL.append(w)
def hnf(rows):
    A=[list(map(int,r)) for r in rows];n=len(A[0]);res=[]
    for c in range(n):
        while True:
            nz=[r for r in A if r[c]]
            if len(nz)<=1: break
            p=min(nz,key=lambda r:abs(r[c]))
            for r in A:
                if r is not p and r[c]:
                    f=r[c]//p[c]
                    for j in range(n): r[j]-=f*p[j]
        nz=[r for r in A if r[c]]
        if nz: res.append(nz[0]);A=[r for r in A if r is not nz[0]]
        A=[r for r in A if any(r)]
    return res
LB=np.array(hnf(gensL));Gr=LB@LB.T//8
assert round(np.linalg.det(Gr))==1 and all(Gr[i,i]%2==0 for i in range(24))
LBi=np.linalg.inv(LB)
def tr2shape(M):
    """Frame shape from traces of powers: tr g^k = sum_{a|k} a m_a"""
    P=np.eye(24);tr=[]
    for k in range(1,61): P=np.round(P@M*8)/8;tr.append(round(np.trace(P)));
    N=next((k for k in range(1,61) if tr[k-1]==24),None)
    if N is None: return None
    m={}
    for a in range(1,N+1):
        if N%a==0:
            s=tr[a-1]-sum(b*m[b] for b in m if a%b==0)
            if s%a: return None
            m[a]=s//a
    return {a:c for a,c in m.items() if c}
if __name__=='__main__':
    import time
    want={name(m) for m in shapes};got={};t0=time.time()
    GG=np.array(G);B=400;W=np.repeat(np.eye(24)[None],B,0);it=0;rng=np.random.default_rng(5)
    for _ in range(40): W=np.round(W@GG[rng.integers(len(GG),size=B)]*8)/8
    while len(got)<42 and time.time()-t0<100:
        it+=B
        for _ in range(3): W=np.round(W@GG[rng.integers(len(GG),size=B)]*8)/8
        P=W.copy();pw=[None,W.copy()];tr=[np.trace(W,axis1=1,axis2=2)]
        for k in range(2,61):
            P=np.round(P@W*8)/8;tr.append(np.trace(P,axis1=1,axis2=2))
            if k<=30: pw.append(P.copy())
        tr=np.round(np.array(tr)).astype(int)          # tr[k-1,b]
        for b in range(B):
            for s in (1,-1):
                t=[tr[k-1,b]*(s if k%2 else 1) for k in range(1,61)]
                for k in range(1,31):                  # shape of (s W)^k
                    tk=[t[(k*q-1)%60] if False else None for q in ()]
                    n=next((q for q in range(1,61//k+1) if k*q<=60 and t[k*q-1]==24),None)
                    if n is None or n==1: continue
                    m={}
                    for a in range(1,n+1):
                        if n%a==0: m[a]=(t[k*a-1]-sum(x*m[x] for x in m if a%x==0))//a
                    q=name({a:c for a,c in m.items() if c})
                    if q in want and q not in got:
                        got[q]=np.rint(LB@(pw[k][b]*(s if k%2 else 1)).T@LBi).astype(int)
    got['1^24']=np.eye(24,dtype=int)
    print('found',len(got),'elements tried',it,'missing',want-set(got))
    for q,T in got.items(): assert (T@Gr@T.T==Gr).all()
    np.savez(sys.argv[1],Gr=Gr,**got)
