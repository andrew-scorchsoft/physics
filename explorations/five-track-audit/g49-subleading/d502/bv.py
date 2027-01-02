"""Extended BV complex of the charge-one D3/D(-1) zero modes (6d (1,0) U(1) + 1 hyper reduced to 0d).
Polynomials: dict {(bosexp tuple, fermion mask): coeff mod P}. Left derivatives, canonical fermion order = bit order."""
import itertools, sys
from collections import defaultdict
import os
P=int(os.environ.get("BVP",2147483629))
eps2=[[0,1],[-1,0]]
def perm_sign(t):
    s=1;t=list(t)
    for i in range(len(t)):
        for j in range(i+1,len(t)):
            if t[i]==t[j]: return 0
            if t[i]>t[j]: s=-s
    return s
pairs=[(A,B) for A in range(4) for B in range(A+1,4)]
# ---- generators ----
B=[];F=[]   # names
info={}     # name -> (parity, weight*2, gh, charge, su2 weight, su4 weight tuple e_A counts)
def e(A,s=1):
    v=[0]*4; v[A]=s; return tuple(v)
def add(name,par,w2,gh,ch,m,v):
    (F if par else B).append(name); info[name]=(par,w2,gh,ch,m,v)
z4=(0,0,0,0)
def addv(a,b): return tuple(x+y for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
fields=[]; anti={}
def fld(name,par,w2,gh,ch,m,v):
    add(name,par,w2,gh,ch,m,v); fields.append(name)
# lower doublet index a=0 -> m=+1, a=1 -> m=-1 ; mu^A weight e_A ; lower A weight -e_A
for a in range(2): fld(('w',a),0,2,0,1,1-2*a,z4)
for a in range(2): fld(('wb',a),0,2,0,-1,1-2*a,z4)
for (A,C) in pairs: fld(('X',A,C),0,2,0,0,0,addv(e(A),e(C)))      # chi^{AB}
for ab in [(0,0),(0,1),(1,1)]: fld(('D',)+ab,0,4,0,0,2-2*(ab[0]+ab[1]),z4)
for A in range(4): fld(('mu',A),1,3,0,1,0,e(A))
for A in range(4): fld(('mub',A),1,3,0,-1,0,e(A))
for a in range(2):
    for A in range(4): fld(('la',a,A),1,3,0,0,1-2*a,e(A,-1))
fld(('c',),1,0,1,0,0,z4)
if os.environ.get("SPECTATOR"):   # a second, coincident D3 used only as an external probe; charge 1000 is its own brane charge
    for a in range(2): fld(('z',a),0,2,0,1001,1-2*a,z4)
    for a in range(2): fld(('zb',a),0,2,0,-1001,1-2*a,z4)
    for A in range(4): fld(('nu',A),1,3,0,1001,0,e(A))
    for A in range(4): fld(('nub',A),1,3,0,-1001,0,e(A))
for f in list(fields):
    par,w2,gh,ch,m,v=info[f]
    add(('*',)+f,1-par,8-w2,-1-gh,-ch,-m,neg(v)); anti[f]=('*',)+f
for a in range(2):
    for A in range(4): add(('g',a,A),0,-1,1,0,1-2*a,e(A,-1))      # gamma_{aA}
for ab in [(0,0),(0,1),(1,1)]: add(('F',)+ab,0,4,0,0,2-2*(ab[0]+ab[1]),z4)
if os.environ.get("D3MULT"):      # constant D3 scalar and gaugino sources, partners of the photon flux F
    for (A,C) in pairs: add(('ph',A,C),0,2,0,0,0,addv(e(A),e(C)))
    for a in range(2):
        for A in range(4): add(('ps',a,A),1,3,0,0,1-2*a,e(A,-1))
    if os.environ["D3MULT"]=="2": add(('c3',),1,0,1,0,0,z4)       # its constant gauge ghost
add(('gs',),0,8,0,0,0,z4)
bi={n:i for i,n in enumerate(B)}; fi={n:i for i,n in enumerate(F)}
nB=len(B)
# ---- algebra ----
def var(n,c=1):
    if n in bi:
        ex=[0]*nB; ex[bi[n]]=1; return {(tuple(ex),0):c%P}
    return {((0,)*nB,1<<fi[n]):c%P}
one={((0,)*nB,0):1}
def msign(a,b):
    """sign of product of masks a then b"""
    s=0; a>>=1
    while a:
        s+=bin(a&b).count('1'); a>>=1
    return -1 if s&1 else 1
def mul(x,y):
    r=defaultdict(int)
    for (b1,f1),c1 in x.items():
        for (b2,f2),c2 in y.items():
            if f1&f2: continue
            r[(tuple(map(int.__add__,b1,b2)),f1|f2)]+=c1*c2*msign(f1,f2)
    return {k:v%P for k,v in r.items() if v%P}
def add_(x,y,c=1):
    r=dict(x)
    for k,v in y.items():
        t=(r.get(k,0)+c*v)%P
        if t: r[k]=t
        else: r.pop(k,None)
    return r
def scal(x,c): return {k:v*c%P for k,v in x.items() if v*c%P}
def dl(x,n):
    r={}
    if n in bi:
        i=bi[n]
        for (b,f),c in x.items():
            if b[i]:
                bb=b[:i]+(b[i]-1,)+b[i+1:]; r[(bb,f)]=c*b[i]%P
    else:
        bit=1<<fi[n]
        for (b,f),c in x.items():
            if f&bit:
                s=-1 if bin(f&(bit-1)).count('1')&1 else 1
                r[(b,f^bit)]=c*s%P
    return r
def parity(x):
    for (b,f) in x: return bin(f).count('1')&1
    return 0
def dr(x,n):
    if n in bi: return dl(x,n)
    r={}; bit=1<<fi[n]
    for (b,f),c in x.items():
        if f&bit:
            hi=bin(f>>(fi[n]+1)).count('1')
            r[(b,f^bit)]=c*(-1 if hi&1 else 1)%P
    return r
def bracket(x,y):
    r={}
    for f in fields:
        s=anti[f]
        a=dr(x,f); b=dl(y,s)
        if a and b: r=add_(r,mul(a,b))
        a=dr(x,s); b=dl(y,f)
        if a and b: r=add_(r,mul(a,b),-1)
    return r
def Delta(x):
    r={}
    for f in fields:
        r=add_(r,dl(dl(x,anti[f]),f),-1 if info[f][0] else 1)
    return r
def prod(*xs):
    r=one
    for x in xs: r=mul(r,x)
    return r
def V(*n): return var(n)
def sym(pref,a,b): return V(pref,min(a,b),max(a,b))
def chiU(A,C):
    if A==C: return {}
    return V('X',A,C) if A<C else scal(V('X',C,A),-1)
def chiL(A,C):
    r={}
    for E,G in itertools.permutations(range(4),2):
        s=perm_sign((A,C,E,G))
        if s and E<G: r=add_(r,V('X',E,G),s)
    return r
E4=[(p,perm_sign(p)) for p in itertools.permutations(range(4))]
def S(*t): return ('*',)+t
