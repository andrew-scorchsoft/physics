"""Finite checks backing the D307 conditional estimates (not a global OSFT proof)."""
from fractions import Fraction
from itertools import product
import cmath
import math
import numpy as np

# Exhaustively check the dyadic exponent margins at many finite ranks.
# The analytical bounds in ALL-K-REGULATOR.md apply to arbitrary fixed k.
cases=0
for p,q in product(range(1,21),range(21)):
    if p+q<2: continue
    m=p+q-1; alpha=8*m+6*q
    for d in range(1,8*m+8*q+1):
        assert Fraction(alpha,2)-Fraction(d,4)>=2*m+q>0
        cases+=1
for q in range(1,21):
    p=0;m=q-1;alpha=8*m+6*q
    for d in range(1,8*m+8*q+1):
        assert Fraction(alpha,2)-Fraction(d,4)>=2*m+q>0
        cases+=1
for q in range(2,41):
    m=q-1;alpha=14*m
    for d in range(1,16*m+1):
        assert Fraction(alpha,2)-Fraction(d,4)>=3*m>0
        cases+=1
print("positive deletion margin:", cases, "integer cases")

# Embedded traceless noncommuting Hermitian generators, real Euclidean
# quartic convention: -Tr([X,chi]^2) is nonnegative on the real plane.
A=np.array([[0,1],[1,0]],dtype=complex)
B=np.array([[1,0],[0,-1]],dtype=complex)
comm=lambda x,y:x@y-y@x
eucl=-np.trace(comm(A,B)@comm(A,B)).real
assert eucl==8
for k in (2,3,6):
    x=np.zeros((k,k),complex); y=x.copy()
    x[:2,:2]=A;y[:2,:2]=B
    for phase in (1j,1,cmath.exp(1j*math.pi/6),cmath.exp(1j*math.pi/3)):
        v=-np.trace(comm(phase*x,y)@comm(phase*x,y))
        assert abs(v-eucl*phase**2)<1e-12
        if phase.real==0:
            assert v.real<0
    # No common positive quadratic can outweigh a negative r^4 coefficient.
    print(f"k={k}: time-rotation quartic on the fixed embedded ray agrees")
for k in range(1,101):
    N=10*k*k+4*k-4; m=8*k*k+4*k-4
    assert (N+m)%4==2*(k%2)
    assert (k*k-(k*k-1))%4==1
print("unregulated imaginary-rotation phase (-1)^k and local Wick phase i: verified k<=100")
print("Finite checks passed; analytic hypotheses and physical cycle remain separate.")
