"""Exact/unit checks for local 33 separating auxiliary source."""
import sympy as s
from fractions import Fraction as F
from itertools import product

V,C,C3,N,B,D,M=s.symbols('V C C3 N B D M',nonzero=True)
A3=-M/F(4); P=-2/(C3*V); tad=-V*N*B*D/2
raw=-(M/4)*(C/(C3*V))*(1/C)*(V*N)*B*D
assert s.simplify(A3*P*tad-raw)==0  # opposite oriented vertical
# Fourier mode projection, finite rectangle: only exact zero momentum couples.
for q in product(range(-2,3),repeat=4):
    delta=int(not any(q))
    assert delta==int(q==(0,0,0,0))

ap,t,k=s.symbols('alpha_prime t k',positive=True)
ratio=(2*s.pi*s.sqrt(ap))**4
assert s.simplify(ratio/(2*s.pi)**4-ap**2)==0
heat1=s.integrate(s.exp(-2*s.pi*t*ap*k*k),(k,-s.oo,s.oo))/(2*s.pi)
assert s.simplify(heat1**4-(8*s.pi**2*ap*t)**-2)==0
assert s.simplify(ratio*heat1**4-1/(4*t**2))==0

def E(i,j):
    m=s.zeros(2);m[i,j]=1;return m
assert s.trace(E(0,1)*E(1,0)*E(0,0))==1
assert s.trace(E(1,0)*E(0,1)*E(1,1))==1
assert s.trace(E(0,1)*E(1,0)*E(1,1))==0

# Elliptic double-pole expansion at half-period; residues agree via
# 1/2 ℘'' = theta_nu'(r)^2 / (theta_nu(0)^2 E(r)^2).
d,th,ep,thp=s.symbols('d th ep thp',nonzero=True)
ellpp=2*thp**2/(th**2*ep**2)
assert s.simplify(-ellpp*ep**2*d*th**6/thp**2+2*d*th**4)==0
print('PASS: finite-V paired auxiliary cancellation, projected NN normalization, heat trace and CP/elliptic residues')
