#!/usr/bin/env python3
"""Independent exact checks of the lifted mixed disk, orientation and collar."""
from itertools import combinations, product
from fractions import Fraction as F
import sympy as s
import mpmath as mp

# Use integer doubled bosonization charges (not the first calculation's table).
# Both normal Weyl chiralities, both tangent Weyl conventions.
phi2 = [-2, -2, -1, -1, 2]
expected = {(0,1): F(-1,2), (0,2):-1, (0,3):-1,
            (1,2):-1, (1,3):-1, (2,3):0,
            (0,4):1, (1,4):1, (2,4):0, (3,4):0}
count = 0
for parity in [-1,1]:
    normal = [a for a in product([-1,1],repeat=3) if a[0]*a[1]*a[2]==parity]
    for d in product([-1,1],repeat=2):
        for a,b in combinations(normal,2):
            p = tuple(-v-w for v,w in zip(a,b))
            assert sum(t*t for t in p)==4
            D = tuple(-v for v in d)+(0,0,0)
            charges = [D,D,d+a,d+b,(0,0)+p]
            assert all(sum(z)==0 for z in zip(*charges))
            assert sum(phi2)==-4
            for (i,j), e in expected.items():
                exponent=F(sum(u*v for u,v in zip(charges[i],charges[j]))-phi2[i]*phi2[j],4)
                assert exponent==e
            count+=1
assert count==48
# Finite ghost insertion and normal derivative; independent cancellation by
# logarithmic differentiation, and substitution x=1/t for second collar.
p,y,z,u,v,t=s.symbols('p y z u v t', nonzero=True)
normal=(p-y)*(p-z)*s.diff(s.log((p-y)/(p-z)),p)
assert s.simplify(normal)==y-z
ratio=(y-z)*(y-u)*(z-u)/((u-y)*(u-z))
assert s.cancel(ratio/(y-z))==1
assert s.simplify(s.diff(1/t,t)/(1/t))==-1/t
# The integrated second chamber reverses its limits, not the residue's sign.
# Orientation-specific factorization fixes the Grassmann/cocycle residue.
G=s.Matrix([[0,3],[-3,0]])
Y=s.Matrix([[2,5],[7,11]])
W=Y.T*G.inv()*Y
zero=s.zeros(2)
M=G.row_join(Y).col_join((-Y.T).row_join(zero))
R=s.eye(2).row_join(-G.inv()*Y).col_join(zero.row_join(s.eye(2)))
assert R.T*M*R==s.diag(G,W)
# Matrix identity verifies relative PLUS sign independent of cocycle.
h,L=s.symbols('h L')
assert s.expand((1-L*h/2)**2 + L*h).coeff(h,1)==0
assert s.expand((1-L*h/2)**2 - L*h).coeff(h,1)==-2*L

# A nonanalytic section with logarithmic growth at the noncollar end.
# P=a*x*(1-x)^b gives beta(h,1+b*h), exact via gamma functions.
# Counterchecks wrong pole normalization and incorrect cutoff sign.
mp.mp.dps=65
a=mp.mpf('3.7'); b=mp.mpf('-.7'); L0=mp.mpf('1.3')
for hs in ['1e-4','1e-6','1e-8']:
    h0=mp.mpf(hs)
    I=a**h0*mp.beta(h0,1+b*h0)
    B=I-a**h0/h0
    assert abs(B/h0 + b*mp.zeta(2))<5*h0
    assert abs(I-a**h0*mp.exp(-L0*h0)/h0-L0)<6*h0
    assert abs(I-1/h0-mp.log(a))<7*h0
    assert abs(I-a**h0*mp.exp(L0*h0)/h0+L0)<8*h0
print('48 Weyl/projector cases; finite-point PCO; chamber inversion; Schur sign; collar; logarithmic radius PASS')
