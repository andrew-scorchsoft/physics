"""Referee's own search for an odd number of families. Imports nothing from ../scripts.

Method, chosen to be unlike the author's (monomials, one-variable polynomials, Hermite form):
 * matter is a list of true irreducibles of SL(n) x SL(n), from the determinant formula for mixed
   tensors [nu-bar ; mu], checked against Weyl's dimension formula;
 * the condition M - M* = N (chi_L - chi_R)(F - F*) is imposed at many exact points of the Lorentz x
   Standard Model torus with 2-adic coordinates (odd integers modulo 2^K);
 * the cubic index comes from the third-order term of each character at exp(eps X), X=(1,1,-2,0,...);
 * the system is solved over the 2-adic integers with smallest-valuation pivoting. An odd N exists for
   some whole-number choice of multiplets if and only if the 2-adic answer contains a unit.
Printed: v2(N) = the smallest power of 2 dividing N over all solutions (0 means odd N exists).
  python two_adic.py        (a few minutes)
"""
import random, itertools, sys, time
from fractions import Fraction as Q
K=1200; MOD=1<<K
rnd=random.Random(20261227)
def parts(n,m=None):
    m=n if m is None else m
    if n==0: yield (); return
    for i in range(min(n,m),0,-1):
        for p in parts(n-i,i): yield (i,)+p
def det(M,red):
    n=len(M)
    if n==0: return 1
    if n==1: return M[0][0]
    return red(sum((-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]],red) for j in range(n) if M[0][j]!=0))
def conj_part(p): return tuple(sum(1 for x in p if x>i) for i in range(p[0])) if p else ()
def mixed(nu,mu,e,es,red):
    """character of [nu-bar;mu], from elementary symmetric functions e (of x) and es (of 1/x).
    Dual Jacobi-Trudi: rows for nu' use es with falling index, rows for mu' use e with rising index."""
    a=conj_part(nu); b=conj_part(mu); q=len(a); p=len(b); N=p+q
    g=lambda L,i: L[i] if 0<=i<len(L) else 0
    M=[]
    for i in range(q):           # reversed order of nu'
        r=q-1-i
        M.append([g(es,a[r]+r-j+ (0) ) if True else 0 for j in range(N)])
    for i in range(p):
        M.append([g(e,b[i]-i-q+j) for j in range(N)])
    # row i of the nu block: index a_r + (i) - j with i = q-1-r
    for i in range(q):
        r=q-1-i; M[i]=[g(es,a[r]+i-j) for j in range(N)]
    return det(M,red)
def weyl_dim(nu,mu,n):
    lam=list(mu)+[0]*(n-len(mu)-len(nu))+[-x for x in reversed(nu)]
    a=b=1
    for i in range(n):
        for j in range(i+1,n):
            if lam[i]!=lam[j]: a*=lam[i]-lam[j]+j-i; b*=j-i
    assert a%b==0; return a//b
def elem(xs,r,red,one=1):
    E=[one]+[0]*r
    for x in xs:
        for j in range(r,0,-1): E[j]=red(E[j]+x*E[j-1])
    return E
class S:   # power series in eps to third order
    __slots__=('c',)
    def __init__(s,c): s.c=c
    def __add__(s,o): o=o if isinstance(o,S) else S([o,0,0,0]); return S([x+y for x,y in zip(s.c,o.c)])
    __radd__=__add__
    def __mul__(s,o):
        if not isinstance(o,S): return S([x*o for x in s.c])
        return S([sum(s.c[i]*o.c[k-i] for i in range(k+1)) for k in range(4)])
    __rmul__=__mul__
    def __ne__(s,o): return True
def index_dim(nu,mu,n):
    ex=lambda a:S([Q(1),Q(a),Q(a*a,2),Q(a**3,6)])
    X=[1,1,-2]+[0]*(n-3); r=sum(nu)+sum(mu)+1
    i=lambda z:z
    v=mixed(nu,mu,elem([ex(a) for a in X],r,i),elem([ex(-a) for a in X],r,i),i)
    if not isinstance(v,S): v=S([Q(v),0,0,0])
    assert v.c[1]==0
    return int(-v.c[3]),int(v.c[0])
# ---- Standard Model weights: (colour1,colour2,weak,6Y*10,extra charge)
C={1:[(0,0)],3:[(1,0),(0,1),(-1,-1)],-3:[(-1,0),(0,-1),(1,1)],
   8:[(0,0)]*2+[(1,-1),(-1,1),(2,1),(-2,-1),(1,2),(-1,-2)],
   6:[(2,0),(0,2),(-2,-2),(1,1),(0,-1),(-1,0)]}
def k(c,w,y6,x=0): return [(p[0],p[1],m,int(round(10*y6)),x) for p in C[c] for m in range(-(w-1),w,2)]
def neg(Z): return [tuple(-x for x in w) for w in Z]
F=k(3,2,1)+k(-3,1,-4)+k(-3,1,2)+k(1,2,-3)+k(1,1,6); ONE=k(1,1,0); F16=F+ONE
def weights(V): return [(a,b)+z for l,r,Z in V for z in Z for a in range(-(l-1),l,2) for b in range(-(r-1),r,2)]
def conj(V): return [(r,l,neg(Z)) for l,r,Z in V]
red=lambda x:x%MOD
def irreps(R,two):
    lab=[(nu,mu) for r in range(R+1) for a in range(r+1) for nu in parts(a) for mu in parts(r-a)]
    if not two: return [(l,None) for l in lab if l!=((),())]
    return [(l,m) for l in lab for m in lab if 0<sum(map(sum,l+m))<=R]
def val(x): return K if x==0 else (x&-x).bit_length()-1
def solve(V,R,two=True,anom=True,odd_only=False,extra=8):
    wV=weights(V); n=len(wV); assert all(sum(w[i] for w in wV)==0 for i in range(7)),'det V != 1'
    basis=[];seen=set(); dual=lambda l:(l[1],l[0]) if l else None
    for l,m in irreps(R,two):
        if odd_only and sum(map(sum,l+(m or ())))%2==0: continue
        orb={(l,m),(dual(l),dual(m))}|({(m,l),(dual(m),dual(l))} if two else set())
        if min(orb,key=str) in seen: continue
        seen.add(min(orb,key=str)); basis.append((l,m))
    idx={}
    def ID(l):
        if l not in idx:
            idx[l]=index_dim(*l,n); assert idx[l][1]==weyl_dim(*l,n)
        return idx[l]
    rows=[]
    need=len(basis)+extra
    labs={x for b in basis for x in b if x is not None}
    while len(rows)<need:
        t=[rnd.getrandbits(K-1)*2+1 for _ in range(7)]; ti=[pow(x,-1,MOD) for x in t]
        pw={}
        def ev(w):
            p=1
            for i,x in enumerate(w):
                if x:
                    if (i,x) not in pw: pw[i,x]=pow(t[i] if x>0 else ti[i],abs(x),MOD)
                    p=p*pw[i,x]%MOD
            return p
        xs=[ev(w) for w in wV]; xi=[ev(tuple(-a for a in w)) for w in wV]
        e,es=elem(xs,R+1,red),elem(xi,R+1,red)
        chV={l:mixed(*l,e,es,red)%MOD for l in labs}
        if two:
            wW=weights(conj(V)); f,fs=elem([ev(w) for w in wW],R+1,red),elem([ev(tuple(-a for a in w)) for w in wW],R+1,red)
            chW={l:mixed(*l,f,fs,red)%MOD for l in labs}
            for l in labs: pass
        row=[]
        for l,m in basis:
            if two:
                x=chV[l]*chW[m]-chV2(chV,dual(l),l,e,es)*chV2(chW,dual(m),m,f,fs)
                if l!=m: x+=chV2(chV,m,m,e,es)*chV2(chW,l,l,f,fs)-chV2(chV,dual(m),m,e,es)*chV2(chW,dual(l),l,f,fs)
            else: x=chV[l]-chV2(chV,dual(l),l,e,es)
            row.append(x%MOD)
        fam=sum(ev((0,0)+z)-ev((0,0)+tuple(-a for a in z)) for z in F)
        row.append(-(t[0]+ti[0]-t[1]-ti[1])*fam%MOD); rows.append(row)
    if anom:
        a=[]
        for l,m in basis:
            if two:
                A=ID(l)[0]*ID(m)[1]
                if l!=m: A+=ID(m)[0]*ID(l)[1]
            else: A=ID(l)[0]
            a.append(A%MOD)
        rows.append(a+[0])
    return n,len(basis),eliminate(rows)
def chV2(d,l,_,e,es):
    if l not in d: d[l]=mixed(*l,e,es,red)%MOD
    return d[l]
def eliminate(M):
    c=len(M[0]); cols=list(range(c)); piv=[]; maxv=0
    M=[r[:] for r in M]; act=list(range(len(M)))
    while True:
        best=None
        for i in act:
            for j in cols:
                if M[i][j]:
                    v=val(M[i][j])
                    if best is None or v<best[0] or (v==best[0] and best[2]==c-1 and j!=c-1): best=(v,i,j)
                    if v==0 and j!=c-1: break
            if best and best[0]==0 and best[2]!=c-1: break
        if best is None: break
        v,i,j=best; assert v<K//2,'raise K'
        maxv=max(maxv,v); u=pow(M[i][j]>>v,-1,MOD)
        M[i]=[(x>>v)*u%MOD for x in M[i]]       # row now has a 1 at j, correct to 2^(K-v)
        for r in act+[p for p,_ in piv]:
            if r!=i and M[r][j]:
                fct=M[r][j]; M[r]=[(x-fct*y)%MOD for x,y in zip(M[r],M[i])]
        M=[[0 if val(x)>=K-300 else x for x in r] for r in M]
        act.remove(i); cols.remove(j); piv.append((i,j))
    pc={j:i for i,j in piv}
    if c-1 not in pc: return 0
    vs=[val(M[pc[c-1]][j]) for j in cols if M[pc[c-1]][j]]
    return min(vs) if vs else None
