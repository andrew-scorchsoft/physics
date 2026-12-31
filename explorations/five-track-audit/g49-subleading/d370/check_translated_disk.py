"""Exact checks of the residue and Chan–Paton forest lemmas, not a full disk amplitude."""
from itertools import combinations
import sympy as s
z=s.symbols("z")
# Generic representative double and higher derivative poles at an open point
# and two bulk images. No simple pole for derivative-only zero-momentum states.
poles=[s.Rational(1,3),s.I,-s.I,s.Rational(2,3)+s.I]
F=sum((i+1)/(z-p)**m for i,p in enumerate(poles) for m in range(2,6))
primitive=sum(-(i+1)/((m-1)*(z-p)**(m-1)) for i,p in enumerate(poles) for m in range(2,6))
assert s.cancel(s.diff(primitive,z)-F)==0
assert all(s.residue(F,z,p)==0 for p in poles)
assert s.limit(primitive,z,s.oo)==0
# On a finite truncated arc the primitive need not vanish.
assert s.simplify(primitive.subs(z,2)-primitive.subs(z,-2))!=0
n=7
edges=list(combinations(range(n),2))
# Exhaust subsets of up to six edges in a seven-vertex graph, testing only forests.
count=0
for m in range(1,n):
    for es in combinations(edges,m):
        parent=list(range(n)); deg=[0]*n
        def root(a):
            while parent[a]!=a:a=parent[a]
            return a
        yes=True
        for x,y in es:
            a,b=root(x),root(y)
            if a==b:yes=False;break
            parent[a]=b;deg[x]+=1;deg[y]+=1
        if yes:
            count+=1
            assert any(d==1 for d in deg)
print("PASS: rational zero-residue identity and nonempty forest degree-one;",count,"forests checked")
