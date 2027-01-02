#!/usr/bin/env python3
"""Exact algebraic BBG/CSG identity test: no imports beyond stdlib."""
from fractions import Fraction as F
from itertools import product

a = range(4)
normal = range(6)
bulk = range(10)
sections = {(0, 1): 2, (0, 4): -2, (1, 5): -2, (4, 5): 2}

def R(i,j,k,l):
    s = sections.get(tuple(sorted((i,j))),0)
    return s if (i,j)==(k,l) else -s if (i,j)==(l,k) else 0

def K(i,j,k):
    if i==0 and j==k:
        return (1,-1,2,-2)[j]
    if i==1 and {j,k} in ({0,1},{2,3}):
        return 1 if {j,k}=={0,1} else 2
    return 0

assert all(sum(R(i,j,i,l) for i in bulk)==0 for j,l in product(bulk,repeat=2))
assert all(R(i,j,k,l)+R(i,k,l,j)+R(i,l,j,k)==0
           for i,j,k,l in product(bulk,repeat=4))
assert all(sum(K(i,j,j) for j in a)==0 for i in normal)

def RT(i,j,k,l):
    return R(i,j,k,l)+sum(K(t,i,k)*K(t,j,l)-K(t,i,l)*K(t,j,k) for t in normal)

def RN(i,j,k,l):
    return R(i,j,k+4,l+4)+sum(K(k,i,t)*K(l,j,t)-K(k,j,t)*K(l,i,t) for t in a)

def S(i,j):
    return sum(R(t,i+4,t,j+4) for t in a)+sum(K(i,t,u)*K(j,t,u) for t,u in product(a,repeat=2))

def RicT(i,j):
    return sum(RT(k,i,k,j) for k in a)

r = sum(RicT(i,i) for i in a)
trS = sum(S(i,i) for i in normal)
assert r == -trS == -16
RT2 = sum(RT(*x)**2 for x in product(a,repeat=4))
RicT2 = sum(RicT(*x)**2 for x in product(a,repeat=2))
RN2 = sum(RN(*x)**2 for x in product(a,a,normal,normal))
S2 = sum(S(*x)**2 for x in product(normal,repeat=2))
C2 = RT2-2*RicT2+F(r*r,3)
S02 = S2-F(trS*trS,6)
bbg = RT2-2*RicT2-RN2+2*S2
# D_op=2S0 from the Jacobi mass; normal chiral spin connection trace=-RN2/2.
# Real H CSG parity-even coefficient, normalised by H/2.
csg = C2+2*F(-RN2,2)+F(1,2)*4*S02
assert (RT2,RicT2,RN2,S2,C2,S02)==(384,128,272,128,F(640,3),F(256,3))
assert bbg==csg==112
print("PASS: ambient Ricci/Bianchi zero, minimal K and trace identity.")
print("RT scalar, tr S:",r,trS)
print("RT2, RicT2, RN2, S2:",RT2,RicT2,RN2,S2)
print("C2, S0^2, BBG, induced CSG:", C2,S02,bbg,csg)
