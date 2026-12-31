"""First dimension-specific scalar Gram relation for six massless legs."""
import sympy as s
from itertools import combinations
v=s.symbols('a:i')
pairs=list(combinations(range(5),2))
G=s.zeros(5)
for (i,j),x in zip(pairs,[*v,-sum(v)]):G[i,j]=G[j,i]=x
d=s.Poly(G.det(method='domain-ge'),*v)
assert d.total_degree()==5
# Complex symmetric Gram matrices of rank <=4 can be factored as V^T eta V
# over C, and zero diagonal/vanishing sum enforce all six null conditions.
# Check this hypersurface equation is squarefree, so its reduced defining
# polynomial has degree five even after the null constraints.
g=d
for x in v:g=s.gcd(g,d.diff(x))
assert g.total_degree()==0
print('5-vector Gram determinant on 6-null conservation slice is homogeneous squarefree degree 5')
# Rank4 four-dimensional momentum fixture from spinors: λ_i arbitrary pairs,
# choose tildeλ_i with row vectors in kernel of λ so total Σ λ_i tildeλ_i^T=0.
L=s.Matrix([[1,0,1,1,1,2],[0,1,1,2,3,1]])
N=s.Matrix.hstack(*L.nullspace())
# Two kernel rows chosen independently; exact check below verifies genericity.
R=N*s.Matrix([[1,3],[2,-1],[4,2],[-1,1]])
P=s.Matrix.hstack(*[s.Matrix(list(L[:,i]*R[i,:])) for i in range(6)])
assert P*s.ones(6,1)==s.zeros(4,1)
assert P.rank()==4
Z=P.nullspace()
assert len(Z)==2
for i,j in combinations(range(6),2):
    assert any(z[i]!=z[j] for z in Z),(i,j)
assert all(any(P[:,i]) for i in range(6))
print('conserving exact rank4 null fixture; each pair-distinct soft shift hyperplane proper',Z)
