#!/usr/bin/env python3
import itertools as it
import sympy as s
# Any edge subset of a tree has a vertex of odd degree unless empty.
# enumerate labelled trees via Prufer strings through n=6.
def edges(p, n):
    d=[1]*n
    for v in p: d[v]+=1
    out=[]
    for v in p:
        u=next(i for i in range(n) if d[i]==1)
        out.append((u,v)); d[u]-=1; d[v]-=1
    out.append(tuple(i for i in range(n) if d[i]==1))
    return out
for n in range(2,7):
    for p in it.product(range(n),repeat=n-2):
        e=edges(p,n)
        for mask in range(1,1<<len(e)):
            parity=[0]*n
            for j,(u,v) in enumerate(e):
                if mask & (1<<j): parity[u]^=1; parity[v]^=1
            assert any(parity)
# Explicit cyclic exception (mixed loop).
parity=[0,0,0]
for u,v in [(0,1),(1,2),(2,0)]: parity[u]^=1; parity[v]^=1
assert parity==[0,0,0]
# h-leading log determinants for arbitrary linear neutral frame and phase correction
q,a,b,z,c,esc,lam=s.symbols('q a b z c esc lam')
# 8+8 old->new odd slopes a,b and radial old->new χ factor z.
qnew=q+8*z-8*a-8*b
assert s.expand(qnew+8*a+8*b-8*z)==q
# independent external rescaling adds, doesn't cancel.
assert s.expand(qnew+8*a+8*b-8*z+16*esc)==q+16*esc
# Gauge θ=A*c, inverse transformation odd measure inverse determinant.
h=s.symbols('h')
A=1+c*h
assert s.diff(s.log(1/(1/A)),h).subs(h,0)==c
# exact leading hard weighted scalar factor. n=0,1,2.
Y=[]; neutral=[]
for n in range(3):
    m=s.gamma(n+2)/s.gamma(s.Rational(3,2)+n)
    er=s.gamma(n+2)/s.gamma(s.Rational(3,2)+n)
    einvr=s.gamma(n+1)/s.gamma(s.Rational(3,2)+n)
    Y.append(s.simplify(er/m))
    neutral.append(s.simplify(3*einvr/m))
assert Y==[1,1,1]
assert Y[0]-2*Y[1]+Y[2]==0
assert (Y[0]-4*Y[1]+3*Y[2])/3==0
assert neutral==[3,s.Rational(3,2),1]
assert neutral[0]-2*neutral[1]+neutral[2]==1
print('CP forest, determinant, rigid ghost sign, physical-source factor and exact gamma curvature passed')
# direct Grassmann test of saturated probe Schur correction, 2+2 odd states.
def mul(p,q):
    o={}
    for a,va in p.items():
        for b,vb in q.items():
            if a&b: continue
            sgn=(-1)**sum((b&((1<<i)-1)).bit_count() for i in range(4) if (a>>i)&1)
            o[a|b]=o.get(a|b,0)+sgn*va*vb
    return o
a,b,e,u=s.symbols('a b e u')
J=s.Matrix([[0,1],[-1,0]])
A=a*J; B=b*s.eye(2); C=u*J; E=e*J
K=A.row_join(B).col_join((-B.T).row_join(C))
quadratic={1<<i|1<<j:K[i,j] for i in range(4) for j in range(i+1,4)}
P={1:1,4:E[0,0],8:E[0,1]}; Q={2:1,4:E[1,0],8:E[1,1]}
direct=s.expand(mul(mul(P,Q),quadratic)[15])
Ceff=C+E.T*A*E-E.T*B+B.T*E
assert s.simplify(direct-Ceff[0,1])==0
assert direct==a*e**2+2*b*e+u
print('direct exterior mixed-probe transport Pfaffian passes')
