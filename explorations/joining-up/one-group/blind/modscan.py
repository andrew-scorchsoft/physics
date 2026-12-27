"""Fast rational-existence test for SL(n,C): is E in the Q-span of odd parts of conjugation-closed reps (z-odd ones), degree<=D?
Evaluated at random points mod p.  A 'no' is only for that degree."""
import numpy as np, itertools, sys, time
from flint import nmod_mat
from core import *
p=2147483629
rng=np.random.default_rng(7)
def powmod(x,e):
    x=x%p; r=np.ones_like(x); e=int(e)
    if e<0: x=inv(x); e=-e
    while e:
        if e&1: r=r*x%p
        x=x*x%p; e>>=1
    return r
def inv(x): return powmod(x,p-2)
class Pts:
    def __init__(s,n):
        g=rng.integers(2,p-1,size=(6,n)); s.t=[[None]*6,[None]*6]; s.g=g; s.c={}
        s.n=n
    def ev(s,w,kind):
        # kind 0:g 1:g^-1 2:g' 3:g'^-1 ; g'=(b,a,h^-1)
        a,b=w[0],w[1]; h=w[2:]
        if kind in(2,3): a,b=b,a; h=[-x for x in h]
        if kind in(1,3): a,b=-a,-b; h=[-x for x in h]
        k=(a,b)+tuple(h)
        if k not in s.c:
            r=np.ones(s.n,dtype=np.int64)
            for i,e in enumerate(k):
                if e:
                    if (i,e) not in s.c: s.c[(i,e)]=powmod(s.g[i],e)
                    r=r*s.c[(i,e)]%p
            s.c[k]=r
        return s.c[k]
_m={}
def monlist(D,parity):
    if (D,parity) in _m: return _m[(D,parity)]
    gens=[(k,i) for i in range(1,D+1) for k in range(4)]
    out=[];seen=set()
    D1={0:1,1:0,2:3,3:2}; C1={0:2,2:0,1:3,3:1}
    def rec(s,rem,cur):
        if cur and sum(i for _,i in cur)%2==parity:
            m=tuple(sorted(cur))
            if m not in seen:
                d=tuple(sorted((D1[k],i) for k,i in m)); c=tuple(sorted((C1[k],i) for k,i in m)); dc=tuple(sorted((C1[k],i) for k,i in d))
                seen.update([m,d,c,dc])
                if d!=m and dc!=m: out.append((m,c==m))
        for j in range(s,len(gens)):
            if gens[j][1]<=rem: rec(j,rem-gens[j][1],cur+[gens[j]])
    rec(0,D,[]); _m[(D,parity)]=out; return out
def test(Vw,D,pts,Efun=None,parity=1):
    n=len(Vw); e=[]
    for k in range(4):
        E=[np.ones(pts.n,dtype=np.int64)]+[np.zeros(pts.n,dtype=np.int64) for _ in range(D)]
        for w in Vw:
            x=pts.ev(w,k)
            for i in range(D,0,-1): E[i]=(E[i]+E[i-1]*x)%p
        e.append(E)
    D1=[1,0,3,2]; C1=[2,3,0,1]
    def val(m):
        r=np.ones(pts.n,dtype=np.int64)
        for k,i in m: r=r*e[k][i]%p
        return r
    rows=[]
    for m,real in monlist(D,parity):
        v=val(m)-val([(D1[k],i) for k,i in m])
        if not real: v=v+val([(C1[k],i) for k,i in m])-val([(C1[D1[k]],i) for k,i in m])
        rows.append(v%p)
    A=np.array(rows)
    Ev=Eval(pts) if Efun is None else Efun(pts)
    M=nmod_mat(len(rows),pts.n,A.ravel().tolist(),p); r0=M.rank()
    M1=nmod_mat(len(rows)+1,pts.n,A.ravel().tolist()+Ev.tolist(),p); return r0==M1.rank(), r0, len(rows)
def Eval(pts):
    r=0
    for w in FAM:
        for s in (1,-1): r=(r+pts.ev((s,0)+w,0)-pts.ev((s,0)+w,1)+pts.ev((s,0)+w,2)-pts.ev((s,0)+w,3))%p
    return r
