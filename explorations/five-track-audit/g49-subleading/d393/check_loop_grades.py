"""Exact combinatorial/Weyl character checks; no microscopic amplitude claim."""
from math import comb
from itertools import product
def coeff(k,a): return comb(2*k,k+a) if 0<=k+a<=2*k else 0
roots=[(2,0),(0,2),(1,1),(1,-1)]
def singlet(k):
    return sum((-1)**sum(t)*coeff(k,sum(i*a for i,(a,b) in zip(t,roots)))*coeff(k,sum(i*b for i,(a,b) in zip(t,roots))) for t in product((0,1),repeat=4))
assert singlet(2)==14 and singlet(4)==594
assert 105==7*5*3
# Degree grading on all-line soft deformation.
def soft(n,nt,nf): return 2*(n-nt-nf)+nt+3*nf/2
assert [soft(8,*x) for x in [(0,0),(1,0),(0,2),(2,0)]]==[16,15,15,14]
# Momentum dimensional counting for leading graphs with n_v derivatives at valence n_v.
for valences in product((4,6,8,10),repeat=4):
    E=4; V=len(valences); I=(sum(valences)-E)//2; L=I-V+1
    assert sum(valences)+6*L-2*I==E+6*L
    assert sum(v-2 for v in valences)//2==L+1
print('Weyl multiplicities n6/n8:',singlet(2),singlet(4))
print('Soft grades of scalar, one B, two fermion, two B:',[soft(8,*x) for x in [(0,0),(1,0),(0,2),(2,0)]])
print('256 leading valence tuples: homogeneity and tension powers pass.')
