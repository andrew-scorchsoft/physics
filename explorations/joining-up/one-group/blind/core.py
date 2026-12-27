"""Characters of G-multiplets restricted to SL2_L x SL2_R x SM torus, and the integer lattice of N.
A weight is (a,b,c1,c2,w,y): twice-spin weights a,b; SU(3) Dynkin weight c1,c2; twice weak isospin w; y=6*hypercharge."""
import numpy as np, itertools, sys
from collections import defaultdict
from flint import fmpz_mat, nmod_mat, fmpz
OFF=512; B=1024
P=[1,B,B**2,B**3,B**4,B**5]            # 60 bits
ZERO=sum(OFF*p for p in P)
def enc(w): return sum((int(x)+OFF)*p for x,p in zip(w,P))
def dec(c):
    c=np.array(c,dtype=np.int64); out=[]
    for i in range(6): out.append(c%B-OFF); c=c//B
    return np.stack(out,-1)
def norm(c,m):
    u,i=np.unique(c,return_inverse=True); s=np.zeros(len(u),dtype=np.int64); np.add.at(s,i.ravel(),m)
    k=s!=0; return u[k],s[k]
def mk(ws):
    d=defaultdict(int)
    for w in ws: d[enc(w)]+=1
    return norm(np.array(list(d),dtype=np.int64),np.array(list(d.values()),dtype=np.int64))
ONE=(np.array([ZERO],dtype=np.int64),np.array([1],dtype=np.int64))
def mul(x,y):
    if len(x[0])<len(y[0]): x,y=y,x
    acc=None
    ch=max(1,int(4e6//max(1,len(x[0]))))
    for i in range(0,len(y[0]),ch):
        c=(x[0][:,None]+y[0][None,i:i+ch]-ZERO).ravel(); m=(x[1][:,None]*y[1][None,i:i+ch]).ravel()
        r=norm(c,m); acc=r if acc is None else norm(np.concatenate([acc[0],r[0]]),np.concatenate([acc[1],r[1]]))
    return acc
def add(x,y,s=1): return norm(np.concatenate([x[0],y[0]]),np.concatenate([x[1],s*y[1]]))
def scale(x,s): return (x[0],x[1]*s)
def dual(x): return norm(2*ZERO-x[0],x[1])
def swap(x):  # complex conjugate rep of the real group: (a,b,h)->(b,a,h^-1)
    w=dec(x[0]); w=np.stack([w[:,1],w[:,0],-w[:,2],-w[:,3],-w[:,4],-w[:,5]],-1)
    c=((w+OFF)*np.array(P,dtype=np.int64)).sum(-1); return norm(c,x[1])
def ext(ws,k):
    """exterior powers e_0..e_k of a weight list"""
    e=[ONE]+[None]*k
    for w in ws:
        c=enc(w)-ZERO
        for i in range(k,0,-1):
            if e[i-1] is None: continue
            t=(e[i-1][0]+c,e[i-1][1])
            e[i]=t if e[i] is None else add(e[i],t)
        # note descending i so each weight used once
    return e
# SM reps
SU2=lambda d:[ (k,) for k in range(-(d-1),d,2)]
C3=[(1,0),(-1,1),(0,-1)]; C3b=[(-x,-y) for x,y in C3]
def sm(c,d,y):
    cs={1:[(0,0)],3:C3,-3:C3b}[c]
    return [(p[0],p[1],w[0],y) for p in cs for w in SU2(d)]
FAM=sm(3,2,1)+sm(-3,1,-4)+sm(-3,1,2)+sm(1,2,-3)+sm(1,1,6)     # 15 left-handed
F5b=sm(-3,1,2)+sm(1,2,-3); F5=[tuple(-x for x in w) for w in F5b]
F10=sm(3,2,1)+sm(-3,1,-4)+sm(1,1,6)
def neg(ws): return [tuple(-x for x in w) for w in ws]
def lor(jl2,jr2,W): return [(a,b)+tuple(w) for a in range(-jl2,jl2+1,2) for b in range(-jr2,jr2+1,2) for w in W]
def Echar():
    x=mk(lor(1,0,FAM)); y=mk(lor(1,0,neg(FAM))); z=mk(lor(0,1,FAM)); t=mk(lor(0,1,neg(FAM)))
    return add(add(x,y,-1),add(z,t,-1),-1)
def odd(x): return add(x,dual(x),-1)
def dom(x):
    w=dec(x[0]); k=(w[:,0]>=0)&(w[:,1]>=0)&(w[:,2]>=0)&(w[:,3]>=0)&(w[:,4]>=0); return x[0][k],x[1][k]
def order_of(E_row,rows,verbose=True):
    """smallest N>0 with N*E_row in the integer span of rows (dicts), or 0 if none."""
    keys=sorted(set(E_row)|set().union(*[set(r) for r in rows])); ix={k:i for i,k in enumerate(keys)}
    p=2147483629
    A=np.zeros((len(rows)+1,len(keys)),dtype=object)
    for i,r in enumerate(rows+[E_row]):
        for k,v in r.items(): A[i,ix[k]]=int(v)
    # random projection of columns, then pivots
    rng=np.random.default_rng(1); m=len(rows)+1
    if len(keys)>m+10:
        R=rng.integers(-1,2,size=(len(keys),m+10)); 
        Q=(A.astype(float)); 
        A=np.array(A.astype(np.int64)@R.astype(np.int64),dtype=object)
    M=nmod_mat(A.shape[0],A.shape[1],[int(v)%p for v in A.ravel()],p)
    r_all=M.rank(); M0=nmod_mat(m-1,A.shape[1],[int(v)%p for v in A[:-1].ravel()],p); R0,r0=M0.rref()
    if verbose: print("   rows",m-1,"cols",len(keys),"rank",r0,"with E",r_all,flush=True)
    if r_all>r0: return 0
    piv=[]; j=0
    for i in range(r0):
        while int(R0[i,j])==0: j+=1
        piv.append(j)
    S=fmpz_mat(m-1,r0,[int(v) for v in A[:-1][:,piv].ravel()]); H=S.hnf()
    e=[fmpz(int(v)) for v in A[-1][piv]]
    # order: solve x H = e over Q (H upper triangular r0 x r0)
    from flint import fmpq
    x=[];den=1
    for i in range(r0):
        t=fmpq(e[i])
        for k in range(i): t-=x[k]*H[k,i]
        t=t/H[i,i]; x.append(t)
        den=int(np.lcm(den,int(t.q))) if den<2**31 else den*int(t.q)//int(fmpz(den).gcd(t.q))
    return den
