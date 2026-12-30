import numpy as np, itertools, random
from flint import fmpz_mat, fmpz_poly
from fractions import Fraction
INF=23
QR={(i*i)%23 for i in range(23)}
# extended QR Golay code
base=[1 if (i in QR) else 0 for i in range(23)]  # includes 0
rows=[]
for s in range(23):
    v=[0]*24
    for i in QR: v[(i+s)%23]=1
    v[23]=sum(v[:23])%2
    rows.append(v)
rows.append([1]*24)
def f2basis(rows):
    B=[];
    for r in rows:
        x=int(''.join(map(str,r)),2)
        for b in B: x=min(x,x^b)
        if x: B.append(x)
    return B
B=f2basis(rows)
if len(B)!=12:
    raise SystemExit('dim %d'%len(B))
code=set()
for m in range(4096):
    x=0
    for i in range(12):
        if m>>i&1: x^=B[i]
    code.add(x)
wt=lambda x:bin(x).count('1')
from collections import Counter
assert Counter(map(wt,code))=={0:1,8:759,12:2576,16:759,24:1}
vec=lambda x:np.array([(x>>(23-i))&1 for i in range(24)],dtype=int)
gens=[2*vec(b) for b in B]
for i in range(24):
    for j in range(i):
        for s in(1,-1):
            v=np.zeros(24,int);v[i]=4;v[j]=4*s;gens.append(v)
v=np.ones(24,int);v[23]=-3;gens.append(v)
H=fmpz_mat([list(map(int,g)) for g in gens]).hnf()
H=fmpz_mat([[H[i,j] for j in range(24)] for i in range(24)]).lll()
L=np.array([[int(H[i,j]) for j in range(24)] for i in range(24)])
G=L@L.T//8
assert int(fmpz_mat(G.tolist()).det())==1 and all(G[i,i]%2==0 for i in range(24))
Li=np.linalg.inv(L.astype(float))
def tolat(M2):  # M2 = 2*matrix acting on row vectors
    A=L@M2/2@Li; R=np.rint(A).astype(int); assert abs(A-R).max()<1e-6
    assert (R@G@R.T==G).all(); return R
def perm(f):
    P=np.zeros((24,24),int)
    for i in range(24): P[i,f(i)]=1
    assert {int(''.join(map(str,(vec(b)@P))),2) in code for b in B}=={True}
    return P
inv=lambda x:pow(x,21,23)
S=perm(lambda i:23 if i==23 else (i+1)%23)
V=perm(lambda i:23 if i==23 else (2*i)%23)
T=perm(lambda i:0 if i==23 else 23 if i==0 else (-inv(i))%23)
def wf(i):
    if i in(23,0): return i
    return (inv(9)*pow(i,3,23))%23 if i in QR else (9*pow(i,3,23))%23
W=perm(wf)
eps=np.diag(1-2*vec(next(x for x in code if wt(x)==8)))
# sextet from tetrad {0,1,2,3}
oct_=[frozenset(np.nonzero(vec(x))[0]) for x in code if wt(x)==8]
t0=frozenset([0,1,2,3]); sext=[t0]+[o-t0 for o in oct_ if t0<=o]
assert len(sext)==6
X=np.zeros((24,24),int)
for k,t in enumerate(sext):
    for i in t:
        for j in t: X[i,j]=(1-(2 if i==j else 0))*(-1 if k==0 else 1)
gensL=[tolat(2*m) for m in(S,V,T,W,eps)]+[tolat(X)]
def rnd(n=40):
    g=np.eye(24,dtype=int)
    for _ in range(n): g=g@random.choice(gensL)
    return g
import sympy
x_=sympy.symbols('x')
cyc={n:fmpz_poly([int(c) for c in sympy.Poly(sympy.cyclotomic_poly(n,x_),x_).all_coeffs()[::-1]]) for n in range(1,121)}
def cpoly(g):
    p=fmpz_mat(g.tolist()).charpoly(); out={}
    for n,c in cyc.items():
        while p.degree()>=c.degree():
            q,r=divmod(p,c)
            if r==0: p=q; out[n]=out.get(n,0)+1
            else: break
        if p.degree()==0: break
    return tuple(sorted(out.items()))
def frame(cp):
    d=dict(cp);f={}
    N=max(d); import math
    N=math.lcm(*d)
    divs=[k for k in range(N,0,-1) if N%k==0]
    for k in divs:
        a=d.get(k,0)
        if a:
            f[k]=a
            for e in range(1,k+1):
                if k%e==0: d[e]=d.get(e,0)-a
    return ' '.join(f'{k}^{f[k]}' for k in sorted(f))
