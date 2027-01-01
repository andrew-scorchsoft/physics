from itertools import combinations
import sympy as s
labels=set(range(6));q=0;k=1
# canonical split: side with q; nontrivial both sides.
parts=[frozenset(c) for n in range(2,5) for c in combinations(labels,n) if q in c]
assert len(parts)==25
moving=[p for p in parts if len(p)==2]
assert len(moving)==5 and set.union(*map(set,moving))==labels
for a,b in combinations(moving,2):
 assert a&b and a-b and b-a and labels-(a|b)
# A singleton cut is compatible with every moving cut, explaining why LSZ/conversion is necessary.
for a in moving: assert {q}<=a
A,B=s.symbols('A B',nonzero=True)
assert s.simplify((-A*B)/(-A*A))==B/A
z=s.symbols('z');c0,c1,c2=s.symbols('c0 c1 c2');f=c0+c1*z+c2*z*z
assert s.rem(f.subs(c0,0),z,z)==0
print('First-soft stable tree-cut incompatibility, singleton loophole and finite quotient: PASS')
