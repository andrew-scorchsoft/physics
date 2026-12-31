"""Reconstruct SWY 3.10 independently by exterior products, not Wolfram output."""
import sympy as s
from itertools import product, combinations

eps=s.Matrix([[0,1],[-1,0]])
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
def sigma(j):
    m=s.zeros(4)
    for a,b in product(range(3),repeat=2):
        m[a,b]=s.LeviCivita(j%3,a,b)
    m[3,j%3]=1 if j<3 else -1
    m[j%3,3]=-m[3,j%3]
    return m if j<3 else s.I*m
def form(j,c):
    mat=s.kronecker_product(sigma(j),pauli[c]*eps)
    return {2**a+2**b:2*mat[a,b] for a,b in combinations(range(8),2) if mat[a,b]}
def wedge(l,r):
    out={}
    for i,u in l.items():
        for k,v in r.items():
            if i&k: continue
            inv=sum((k%(1<<b)).bit_count() for b in range(8) if i>>b&1)
            out[i+k]=out.get(i+k,0)+(-1)**inv*u*v
    return out
four={}
for c,d in product(range(3),repeat=2):
    x={}
    for j in range(6):
        for i,w in wedge(form(j,c),form(j,d)).items():
            x[i]=x.get(i,0)+w
    four[c,d]=x
for a,b,c,d in product(range(3),repeat=4):
    value=wedge(four[a,c],four[b,d]).get(255,0)
    expect=1536*(3*(a==b and c==d)+3*(a==d and b==c)-2*(a==c and b==d))
    assert value==expect,(a,b,c,d,value,expect)
print("SWY (3.10), all 81 Grassmann tensor entries including sign and coefficient 1536 pass")
