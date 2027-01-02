"""Exact finite local checks, not the complete annulus."""
import sympy as s
from itertools import product
from fractions import Fraction as F

# Local X+2 contact constant: first derivative term and total derivative.
assert -F(1,4)*(0+1)==-F(1,4)
assert -F(1,4)*(-2+1)==F(1,4)
for p in range(2,41):
    assert (3+2*p)-2-(p+1)-1>0
for p in range(1,41):
    assert (3+2*p)-1-(p+1)-1>0
# Exactly two ghost-number rows in the ordered R/NS double-cubic degeneration.
rows=[]
for ra,rb in [(2,1),(1,2)]:
    for na,nb in [(1,1),(0,2),(2,0)]:
        if 1+ra+na-1==3 and 1+rb+nb==3:rows.append((ra,rb,na,nb))
assert rows==[(2,1,1,1),(1,2,2,0)]
assert sum([F(-3,2),F(1,2),-1])==-2
assert sum([F(-1,2),F(-1,2),-1])==-2
assert sum([F(-3,2),F(-1,2),0])==-2
assert sum([F(-1,2),F(1,2),-2])==-2

# Torus-independent disk primitive / exact B.1 seam Laurent average.
p,R,w,a=s.symbols('p R w a',nonzero=True)
assert s.limit(R**2*(1/(R-p)-1/R),R,s.oo)==p
assert s.simplify(1/(1-p)-1-p/(1-p))==0
f=(2*a+w)/(2*a-w)
assert s.residue(f/w,w,0)==1
assert s.residue(f/(1-f)/w,w,0)==-s.Rational(1,2)
assert s.simplify(f/(1-f)+a/w+s.Rational(1,2))==0
# Six-dimensional normalized Clifford antisymmetric matrices.
def epsilon(ids):
    if len(set(ids))!=len(ids):return 0
    return (-1)**sum((1 if i>j else 0) for k,i in enumerate(ids) for j in ids[k+1:])
sig=[]
for n in range(3):
    for sign in [1,-1]:
        M=s.Matrix(4,4,lambda i,j: epsilon((n,i,j)) if i<3 and j<3
            else sign*((1 if i==n and j==3 else -1 if j==n and i==3 else 0)))
        if sign==-1:M=s.I*M
        assert M*M.conjugate().T==s.eye(4)
        sig.append(M)
assert len(sig)==6
for i in range(4):
    assert sum(abs(M[i,j])**2 for M in sig for j in range(4))/2==3
assert F(3,4)-F(1,8)==F(5,8)
assert F(1,4)*2==F(1,2)
# CP closure of one ordered row; opposite mixed seam orientation at other disk.
def E(i,j):
    m=s.zeros(2);m[i,j]=1;return m
assert s.trace(E(0,1)*E(1,0)*E(0,0))==1
assert s.trace(E(1,0)*E(0,1)*E(0,0))==0
assert s.trace(E(1,0)*E(0,0)*E(0,1))==1
# Closed RR exceptional ghost budget.
assert F(-3,2)+F(-1,2)+F(-1,2)+F(1,2)==-2
print('PASS: literal X0 contacts, tower exclusion, two ordered ghost rows, B.1 contour means, Clifford and CP magnitudes')
