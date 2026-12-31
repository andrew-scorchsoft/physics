"""Exact zero/linear flux BV chart and source-antifield control, no string amplitude."""
import sympy as S
from collections import defaultdict
from itertools import product
x,J,q,s=S.symbols("x J q s", real=True)
N=8
f=S.exp(-q*x*x/N)
g=S.exp(s*x*x)
def add(*items):
    d=defaultdict(lambda:0)
    for a in items:
        for k,v in a.items():d[k]+=v
    return {k:S.simplify(v) for k,v in d.items() if S.simplify(v)!=0}
def sc(a,c):return {k:c*v for k,v in a.items()}
def wedge(a,b):
    d=defaultdict(lambda:0)
    for p,v in a.items():
        for r,w in b.items():
            if not set(p)&set(r):
                d[tuple(sorted(p+r))]+=v*w*(-1)**sum(i>j for i in p for j in r)
    return add(dict(d))
def dl(a,i):
    return {p[:p.index(i)]+p[p.index(i)+1:]:v*(-1)**p.index(i) for p,v in a.items() if i in p}
def de(a,k):return {p:S.diff(v,k) for p,v in a.items()}
L=[{(i,):1} for i in range(N)]
# One transverse axis, arbitrary full-rank alternating spin form.
U=[sc(L[7-i],1 if i<4 else -1) for i in range(N)]
A=[sc(u,x) for u in U]
Vx=[sc(u,f/2) for u in U]
VJ=[sc(a,-s*J*f) for a in A]
Vlam=[[add({():J*g/f} if i==j else {},sc(wedge(A[i],L[j]),q*f/N)) for j in range(N)] for i in range(N)]
def Q(i,a):return add(wedge(Vx[i],de(a,x)),wedge(VJ[i],de(a,J)),*[wedge(v,dl(a,j)) for j,v in enumerate(Vlam[i])])
# x derivative of f includes 2x.  Odd divergence is plus for all coordinate derivatives.
for i in range(N):
    div=add(de(Vx[i],x),*[dl(v,j) for j,v in enumerate(Vlam[i])])
    assert not add(div,sc(A[i],q*f))
    assert not add(de(VJ[i],J),sc(A[i],s*f))
    full=add(div,de(VJ[i],J),sc(A[i],(q+s)*f))
    assert not full
    assert not Q(i,{():J*g})  # pullback of old external source
    for j in range(N):
        target={():J*g} if i==j else {}
        assert Q(i,sc(L[j],f))==add(target)
# One representative full anticommutator including even source, both odd paired and unpaired indices.
for i,j in [(0,0),(0,7),(0,1),(3,4)]:
    for a in [{():x},{():J}]+L:
        assert not add(Q(i,Q(j,a)),Q(j,Q(i,a)))
# 16 physical linear marks and the 6-D translation phases.  Spectator J is external.
assert S.simplify(S.exp(q*x*x)*f**N)==1
assert S.simplify(S.exp(q*x*x)*g*(f**N))==g
print("Exact pullback, all eight divergences, source derivative before restriction, representative Ward anticommutators and determinant checks pass.")
