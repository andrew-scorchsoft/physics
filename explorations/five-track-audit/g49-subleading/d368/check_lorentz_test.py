"""Specific n=5 p9 local D-term component: exact O(soft momentum) test."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from fractions import Fraction as F
import sympy as sp

pairs=list(combinations(range(4),2))
epairs=[((0,1),(2,3),1),((0,2),(1,3),-1),((0,3),(1,2),1)]
def wedge(p,q):
    r=defaultdict(int)
    for a,x in p.items():
        for b,y in q.items():
            if a&b: continue
            inversions=sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)
            r[a|b]+=(-1 if inversions%2 else 1)*x*y
    return {m:x for m,x in r.items() if x}
def add(*ps):
    d=defaultdict(int)
    for p in ps:
        for b,x in p.items():d[b]+=x
    return {m:x for m,x in d.items() if x}
def scl(p,c):return {m:x*c for m,x in p.items() if x*c}

lam=[(1,0),(0,1),(1,2),(2,-1),(1,-2)]
tls=[(1,2),(2,1),(1,3),(-1,2),(2,3)]
idx={(i,a):8+4*i+a for i in range(2) for a in range(4)}
idx.update({(4,0):16,(4,1):17})
target=((1<<10)-1)<<8
v={(0,1):2,(2,3):3,(0,2):1,(1,3):-2}

def fixture(e):
    def t(i,a):
        p={}
        mul=e if i==4 else 1
        if tls[i][0]*mul:p[1<<a]=tls[i][0]*mul
        if tls[i][1]*mul:p[1<<(4+a)]=tls[i][1]*mul
        if (i,a) in idx:p[1<<idx[i,a]]=1
        return p
    x=[{(a,b):wedge(t(i,a),t(i,b)) for a,b in pairs} for i in range(5)]
    W=[add(*(scl(d[ab],v.get(ab,0)) for ab in pairs)) for d in x]
    C={}
    for i,j in combinations(range(5),2):
        C[i,j]=add(*(scl(add(wedge(x[i][a],x[j][b]),wedge(x[i][b],x[j][a])),sgn)
                     for a,b,sgn in epairs))
    def c(i,j):return C[tuple(sorted((i,j)))]
    P=add(*(wedge(W[l],add(*(wedge(c(i,j),c(k,m)) for ((i,j),(k,m)) in
             [((R[0],R[1]),(R[2],R[3])),
              ((R[0],R[2]),(R[1],R[3])),
              ((R[0],R[3]),(R[1],R[2]))])))
             for l in range(5) for R in [[i for i in range(5) if i!=l]]))
    # P5 = (3/5) Σ_l W_l Σ B_ij B_kl, with B=4*C.
    P={a^255:F(x*48,5) for a,x in P.items() if a&255==255}
    D={0:1}
    for a in range(4):
        for s in range(2):
            Q={1<<idx[i,a]:lam[i][s]*(e if i==4 else 1)
               for i in [0,1,4] if (i,a) in idx}
            D=wedge(D,Q)
    return wedge(D,P).get(target,0)

# A(p_soft) is polynomial in z=e^2: Qbar removes at most two soft θs;
# δQ⁸ restores exactly as many in the chosen scalar component.
z=sp.symbols('z')
vals=[fixture(e) for e in [0,1,2,3]]
P=sp.interpolate([(e**2,x) for e,x in enumerate(vals)],z).expand()
assert P==499200+288000*z+2589696*z*z
assert fixture(4)==P.subs(z,16)
# Independent hard seed calibration from the three dotted bracket pairings.
def br(i,j):
    return tls[i][0]*tls[j][1]-tls[i][1]*tls[j][0]
# Overall constant obtained by the polar B seed (each B carries four
# epsilon-contracted terms); 384 is fixed by saturation on the unit chart.
A4=384*sum((br(i,j)*br(k,l))**2 for i,j,k,l in
          [(0,1,2,3),(0,2,1,3),(0,3,1,2)])
print("contact scalar component (z=e^2):",P)
print("leading value divided by W_soft:",fixture(0)/v[0,1])
# separate absolute calibration is by the earlier exact exterior tests; the
# nonzero derivative is independent of the global normalization.
assert fixture(0)/v[0,1]==A4
print("hard tensor and leading translation agree:",A4)
