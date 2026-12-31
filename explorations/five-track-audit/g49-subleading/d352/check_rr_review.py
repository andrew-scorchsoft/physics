from itertools import product
from fractions import Fraction as F
import sympy as S
weights = [tuple(F(i,2) for i in signs) for signs in product((-1,1), repeat=5)
           if signs.count(-1)%2==0]
s = (F(0),F(0),F(1,2),F(1,2),F(1,2))
t = (F(0),F(0),F(1,2),F(-1,2),F(-1,2))
from collections import Counter
c=Counter()
for A in weights:
    for B in weights:
        if any(a+b+x+y for a,b,x,y in zip(A,B,s,t)): continue
        e=sum(x*(a-b) for x,a,b in zip(s,A,B))
        J=1 if B[0]!=B[1] else -1
        assert sum(a*b for a,b in zip(A,B))==F(-3,4)
        c[e,J]+=1
assert c=={(F(1),1):2,(F(-1),1):2,(F(0),-1):4}
phi=S.symbols('phi', real=True)
ratio=(4*(1-2*S.sin(phi/2)**2)-4)/(4*S.I*S.sin(phi/2)*S.cos(phi/2))
assert S.simplify(ratio-2*S.I*S.tan(phi/2))==0
h=S.symbols('h',positive=True)
assert S.simplify(S.diff(S.log(h**-2),h)+S.diff(S.log(16*h**2),h))==0
print('mixed RR R spin count, angular sign and fixed-h determinant derivative pass')
