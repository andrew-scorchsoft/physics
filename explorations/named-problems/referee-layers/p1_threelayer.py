# Phase 1, claim 3. M(G)=sum_{S subset middles} z^|S| prod_y f(|S cap N_y|), G given by counts of middle 'types' T subset bottoms.
import numpy as np, itertools, math, sys
from math import comb,lgamma,log,pi
def fs(z,f0): return np.array([f0,z**-9,z**16,z**-8,1])
def h(u,z,f): return sum(comb(u,t)*z**t*f[min(t,4)] for t in range(u+1))
def comps(n,k):
    if k==1: yield (n,); return
    for i in range(n+1):
        for r in comps(n-i,k-1): yield (i,)+r
def tables(b,c,z,f):
    # vec over states 5^c after multiplying (1+z x^T)^n ; precompute operators
    st=list(itertools.product(range(5),repeat=c)); ix={s:i for i,s in enumerate(st)}
    F=np.array([np.prod([f[t] for t in s]) for s in st])
    Ops=[]
    for T in range(2**c):
        A=np.eye(5**c,dtype=complex)
        for s in st:
            t=tuple(min(4,s[y]+(T>>y&1)) for y in range(c)); A[ix[t],ix[s]]+=z
        Pw=[np.eye(5**c,dtype=complex)]
        for _ in range(b): Pw.append(A@Pw[-1])
        Ops.append(Pw)
    return F,Ops,ix[(0,)*c]
def scan(b,c,z,f):
    F,Ops,i0=tables(b,c,z,f); nT=2**c; out=[]
    # recursion over types, carrying row vectors (F^T A..)
    def rec(T,left,row,cn):
        if T==nT-1:
            out.append((cn+(left,),row@Ops[T][left][:,i0])); return
        for k in range(left+1): rec(T+1,left-k,row@Ops[T][k] if k else row,cn+(k,))
    rec(0,b,F.astype(complex),()); return out
if __name__=="__main__":
    for be in (pi/3,1.1,1.25,1.4,pi/2-.02,1.7, 3*pi/8,pi/2):
        z=np.exp(-2j*be)
        for name,f0 in (("1+z",1+z),("z",z),("1",1)):
            f=fs(z,f0); line=[]
            for c,ss in ((2,(3,4,6,8,12,16)),):
                for s in ss:
                    b=s*c; o=scan(b,c,z,f); hh=abs(h(s,z,f))**c
                    bal=tuple(s if T in [1<<y for y in range(c)] else 0 for T in range(2**c))
                    chk=[v for k,v in o if k==bal][0]
                    assert abs(chk-h(s,z,f)**c)<1e-7*abs(chk)
                    r,k=max((abs(v)/hh,k) for k,v in o if k!=bal)
                    line.append("s%d:%.4f%s"%(s,r,k if r>=1 else ""))
            print("beta %.3f f0=%s c=2"%(be,name)," ".join(line),flush=True)
