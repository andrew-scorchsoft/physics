"""Exact search: which family numbers N can SL(n,C) matter give when V has only half-integer spin?

V = V1 is a list of (2j_L+1, 2j_R+1, K-weights).  All representations of SL(n,C) (as a real group)
of total rank <= r and odd rank are integer combinations of monomials in
e_k(V), e_k(V*), e_k(W), e_k(W*), W = conj V.  For each V we solve over the INTEGERS
    M - M* = N (chi_L - chi_R)(F - F*),     cubic index = 0 (optional)
and print the gcd of all N reachable.  Characters are pushed to one variable by a random
cocharacter, so "gcd" is exact up to accidental collisions, which can only make it too small
(the claims it is used for are lower bounds on the 2-part, plus explicit re-verified solutions).
"""
import sys, random, itertools
from math import comb, factorial, gcd
from flint import fmpz_poly, fmpz_mat, nmod_mat
from functools import lru_cache

# K-weights: (c1,c2,w,6Y) colour in the basis t1,t2,t3 -> we store (t1,t2,t3) exponents mod (1,1,1)
def k(col, weak, y6):
    C = {'1':[(0,0)], '3':[(1,0),(0,1),(-1,-1)], '3b':[(-1,0),(0,-1),(1,1)]}[col]
    W = {1:[0],2:[1,-1],3:[2,0,-2]}[weak]
    return [(c[0],c[1],w,y6) for c in C for w in W]
def dualK(Z): return [tuple(-x for x in w) for w in Z]
def lam2(Z): return [tuple(x+y for x,y in zip(Z[i],Z[j])) for i in range(len(Z)) for j in range(i)]
F15 = k('3',2,1)+k('3b',1,-4)+k('3b',1,2)+k('1',2,-3)+k('1',1,6)
ONE = k('1',1,0)
F16 = F15+ONE

def spinweights(d): return list(range(-(d-1),d,2))

def restrict(V, h):   # list of integers = weights evaluated on cocharacter h=(a,b,c1,c2,w,y)
    out=[]
    for dl,dr,Z in V:
        for z in Z:
            for a in spinweights(dl):
                for b in spinweights(dr):
                    out.append(a*h[0]+b*h[1]+sum(x*y for x,y in zip(z,h[2:])))
    return out

def conjV(V): return [(dr,dl,dualK(Z)) for dl,dr,Z in V]

def lin(ws, S):  # sum of t^(w) shifted by S
    c={}
    for w in ws: c[w+S]=c.get(w+S,0)+1
    m=max(c); return fmpz_poly([c.get(i,0) for i in range(m+1)])

def elem(ws, S, r):  # e_0..e_r, e_k shifted by k*S
    E=[fmpz_poly([1])]+[fmpz_poly([0])]*r
    c={}
    for w in ws:
        x=fmpz_poly([0]*(w+S)+[1])
        for j in range(r,0,-1): E[j]=E[j]+x*E[j-1]
    return E

def partitions(n, m=None):
    if m is None: m=n
    if n==0: yield (); return
    for i in range(min(n,m),0,-1):
        for p in partitions(n-i,i): yield (i,)+p

def monos(rank):
    seen=set()
    for r4 in itertools.product(range(rank+1),repeat=4):
        if sum(r4)!=rank: continue
        for ps in itertools.product(*[list(partitions(x)) for x in r4]):
            v,vd,w,wd=ps
            orb=[(v,vd,w,wd),(vd,v,wd,w),(w,wd,v,vd),(wd,w,vd,v)]
            m=min(orb)
            if m in seen: continue
            if len({orb[0],orb[2]})==1 and False: continue
            seen.add(m); yield m

def cub(n,j): return 0 if j==0 else sum((-1)**0 for _ in ())+ (factorial(n-3)*(n-2*j)//(factorial(n-j-1)*factorial(j-1)) if j<n else 0)

def anomaly(m,n):   # cubic index of m + sigma(m) in the first factor
    dims=[comb(n,j) for p in m for j in p]
    tot=0; full=1
    for d in dims: full*=d
    for sgn,p in zip((1,-1,1,-1),m):
        for j in p:
            tot+= sgn*cub(n,j)*(full//comb(n,j))
    return tot

def build(V, ranks, seeds=(1,2), big=900, use_anom=True):
    n=sum(dl*dr*len(Z) for dl,dr,Z in V)
    ms=[m for r in ranks for m in monos(r)]
    rows=[]
    R=max(ranks)
    for s in seeds:
        rnd=random.Random(s)
        h=[rnd.randint(big//3,big) for _ in range(6)]
        h[5]=h[5]//2
        v=restrict(V,h); w=restrict(conjV(V),h)
        S=max(abs(x) for x in v+w)
        Es=[elem(x,S,R) for x in (v,[-y for y in v],w,[-y for y in w])]
        top=2*R*S+1
        def ev(m, order):
            p=fmpz_poly([1]); r=0
            for g,part in zip(order,m):
                for j in part: p*=Es[g][j]; r+=j
            return p,r
        cols=[]
        for m in ms:
            p,r=ev(m,(0,1,2,3)); q,_=ev(m,(2,3,0,1))
            c=[int(x) for x in (p+q).coeffs()]
            c=[0]*((R-r)*S)+c; c+= [0]*(2*R*S+1-len(c))
            d=[c[R*S+i]-c[R*S-i] for i in range(1,R*S+1)]
            cols.append(d)
        f={}
        for z in F15:
            zz=sum(x*y for x,y in zip(z,h[2:]))
            for sg,lh in ((1,h[0]),(-1,h[1])):
                for e in (1,-1):
                    for sd in (1,-1):
                        x=e*lh+sd*zz; f[x]=f.get(x,0)+sg*sd
        cols.append([-f.get(i,0) for i in range(1,R*S+1)])
        rr=set(zip(*cols)); rr.discard(tuple([0]*len(cols)))
        rows+=list(rr)
    if use_anom: rows.append(tuple(anomaly(m,n) for m in ms)+(0,))
    return n,ms,rows

def reduce_rows(rows, p=2305843009213693951):
    rows=sorted(set(rows), key=lambda r:(sum(x!=0 for x in r),max(abs(x) for x in r)))
    M=nmod_mat(len(rows),len(rows[0]),[x%p for r in rows for x in r],p)
    T=M.transpose().rref(); T=T[0] if isinstance(T,tuple) else T
    piv=[];c=0
    for i in range(T.nrows()):
        while c<T.ncols() and int(T[i,c])==0: c+=1
        if c==T.ncols(): break
        piv.append(c)
    return [rows[i] for i in piv]

def minimal(V, ranks, use_anom=True, want=False, **kw):
    n,ms,rows=build(V,ranks,use_anom=use_anom,**kw)
    E=reduce_rows(rows); r=len(E); m=len(E[0])
    # kernel lattice via HNF of [E^T | I]
    A=fmpz_mat(m,r+m,[ (E[j][i] if j<r else int(j-r==i)) for i in range(m) for j in range(r+m)])
    H=A.hnf()
    ker=[[int(H[i,j]) for j in range(r,r+m)] for i in range(m) if all(H[i,j]==0 for j in range(r))]
    g=0
    for v in ker: g=gcd(g,v[-1])
    if want: return n,len(ms),r,g,ker,ms
    return n,len(ms),r,g
