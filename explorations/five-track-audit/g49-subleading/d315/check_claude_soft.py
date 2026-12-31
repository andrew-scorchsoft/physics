"""Item 2. Independent inventory via weights (separate from check_quantum and check_attack): count singlets of SU2L x SU2R x SU4 by
highest-weight subtraction, for every one-soft-scalar block of cost<=4, all theta degrees."""
from collections import Counter
from itertools import combinations, combinations_with_replacement as cwr
import random, sympy as sp
from sympy.combinatorics import Permutation
from fractions import Fraction as Fr
# SU4 weights as 4-vectors mod (1,1,1,1) -> Dynkin labels
def dyn(v): return (v[0]-v[1],v[1]-v[2],v[2]-v[3])
E4=[tuple(int(i==j) for j in range(4)) for i in range(4)]
four=[dyn(e) for e in E4]; fbar=[tuple(-x for x in d) for d in four]
six=[tuple(a+b for a,b in zip(four[i],four[j])) for i,j in combinations(range(4),2)]
th=[(s,0)+f for s in(1,-1) for f in four]        # theta (2,1,4)
lam=[(0,s)+f for s in(1,-1) for f in fbar]        # lambda (1,2,4bar)
mu=[(0,0)+f for f in four]; w=[(0,1)+(0,0,0),(0,-1)+(0,0,0)]; chi=[(0,0)+s for s in six]
add=lambda vs: tuple(map(sum,zip(*vs))) if vs else (0,)*5
def ext(ws,k): return Counter(add(c) for c in combinations(ws,k))
def symm(ws,k): return Counter(add(c) for c in cwr(ws,k))
def conv(*cs):
    r=Counter({(0,)*5:1})
    for c in cs:
        n=Counter()
        for a,x in r.items():
            for b,y in c.items(): n[tuple(i+j for i,j in zip(a,b))]+=x*y
        r=n
    return r
from itertools import permutations
def singlets(ch):  # Weyl: sum_w det(w) mult(rho - w rho)
    t=0
    rho4=(3,2,1,0)
    for p in permutations(range(4)):
        s=Permutation(list(p)).signature()
        d=dyn(tuple(rho4[i]-rho4[p[i]] for i in range(4)))
        for l in (0,1):
            for r in (0,1): t+=s*(-1)**(l+r)*ch.get((2*l,2*r)+d,0)
    return t
print("one-soft-scalar blocks with cost<=4 (cost, content, {theta degree: singlets})")
out={}
for nb in range(3):
  for nx in range(3):
    for nm in range(2):
      for nl in range(2):
        cost=2*nb+2*nx+3*(nm+nl)
        if cost>4: continue
        if (nb+nm)%2: continue      # boundary-changing charge
        ch0=conv(*( [Counter(w)]*nb ),symm(chi,nx),*([Counter(mu)]*nm),ext(lam,nl))
        r={q:singlets(conv(ch0,ext(th,q))) for q in range(9)}
        r={q:v for q,v in r.items() if v}
        print(cost,dict(w=nb,chi=nx,mu=nm,lam=nl),r); out[nb,nx,nm,nl]=r
assert out[2,0,0,0]=={0:1,8:1}
# chi-only rows live on a pure DD disk: killed by translation+Spin(10); w wbar row = t r (c+c8 theta^8).

# All-bottom polynomial at conserved, generic, complex null momenta
random.seed(7); c=lambda:complex(random.gauss(0,1),random.gauss(0,1))
for _ in range(4):
    d=[(c(),c()) for _ in range(4)]; u=[(c(),c()) for _ in range(2)]
    # solve u3,u4 from sum u_i d_i^T=0
    M=sp.Matrix([[d[2][0],d[3][0]],[d[2][1],d[3][1]]]); R=-sp.Matrix([[sum(u[i][a]*d[i][b] for i in range(2)) for a in range(2)] for b in range(2)])
    X=M.inv()*R; u+= [tuple(complex(x) for x in X.row(i)) for i in range(2)]
    br=lambda s,i,j:s[i][0]*s[j][1]-s[i][1]*s[j][0]
    B=[(br(d,0,i)*br(d,j,k))**2 for i,j,k in((1,2,3),(2,1,3),(3,1,2))]
    s_=[br(u,0,i)*br(d,0,i) for i in(1,2,3)]
    # polynomial should be prop. to s^2+t^2+u^2: B_i/s_i^2 constant
    assert abs(sum(B))>1e-6 and max(abs(b/x**2-B[0]/s_[0]**2) for b,x in zip(B,s_))<1e-9
    print("all-bottom sum",sum(B),"B/s^2",[b/x**2 for b,x in zip(B,s_)],"mandelstam sum",abs(sum(s_)))
# -1/80 control and its grade
r=sp.symbols('r',positive=True); f=sp.exp(-r**2)*(1-sp.Rational(3,2)*r**2+sp.Rational(2,5)*r**4)
Ip=lambda p,f:sp.integrate(sp.expand(r**p*sp.exp(-r**2)*f),(r,0,sp.oo))
print("control I7,I4,I5/I3(1):",Ip(7,f),sp.simplify(Ip(4,f)),Ip(5,f)/Ip(3,sp.Integer(1)))
print("disk theta^8 (wb w)^k in scaled r carries g^((k-2)/2):",{k:Fr(k-2,2) for k in range(1,5)},"-> only k=1 at g^(-1/2); Taylor of r f(r):",sp.series(r*f,r,0,8))
# soft step: e_n=8b-(6+n)c
n,b,cc=sp.symbols('n b c'); e=lambda n:8*b-(6+n)*cc; print("Delta^2 e =",sp.expand(e(2)-2*e(1)+e(0)))
assert sp.expand(e(2)-2*e(1)+e(0))==0 and Ip(5,f)/Ip(3,sp.Integer(1))==-sp.Rational(1,80) and Ip(7,f)==0
