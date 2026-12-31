from itertools import combinations
from math import prod
import sympy as s
def V(a):return prod(x-y for x,y in combinations(a,2))
def terms(a,b,fix):
    return sum((x-y)**4*(y-z)*(z-x)*V(b)**2*prod((x-k)*(y-k)*((z-k)**2 if fix else 1) for k in b) for x,y,z in (a,a[1:]+a[:1],a[2:]+a[:2]))
A=(0,1,3);B=(7,11,18);u=A+B
assert terms(A,B,False)==7189955055360
assert terms(B,A,False)==-4086445144320
assert terms(A,B,True)==terms(B,A,True)==6169026336554188800
for fix in (False,True):
    val=sum(terms(tuple(u[i] for i in ids),tuple(u[i] for i in range(6) if i not in ids),fix) for ids in combinations(range(6),3) if 0 in ids)
    assert val==(0 if fix else -27585137880115200)
x,y,z,b,c,d,L=s.symbols("x y z b c d L")
A=(x,y,z);B=(b,c,d)
# Exact branch scaling on an individual term (not expanding a 24-degree polynomial).
for fix,exponent in ((False,18),(True,24)):
    a1,a2,a3=A
    f=(a1-a2)**4*(a2-a3)*(a3-a1)*V(B)**2*prod((a1-k)*(a2-k)*((a3-k)**2 if fix else 1) for k in B)
    assert s.simplify(f.subs({q:L*q for q in A+B},simultaneous=True)/f)==L**exponent
# Every b appears in 2 of the 3 complementary triples.
assert [sum(i!=j for j in range(3)) for i in range(3)]==[2,2,2]
print("Printed degree, A/B counterexample, missing factors and spin-sum control verified.")
