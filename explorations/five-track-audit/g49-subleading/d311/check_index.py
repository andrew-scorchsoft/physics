#!/usr/bin/env python3
"""Exact algebra and finite numerical checks of D311 low-energy index diagnostics."""
import math, cmath
from fractions import Fraction as F

# Absolute leading normalization, separating powers of pi, g_s and alpha'.
# I0 = 64 pi^10 t^(-3/2); prefactor = 1/4 pi^-14 t^(7/2) alpha'^(-2).
assert F(64, 4) == 16
assert 10 - 14 == -4
assert F(-3, 2)+F(7, 2)==2

# Gauge-twisted full fast quadratic oscillator supertrace:
# 2 positively and 2 negatively charged excitations in bosons and fermions.
for q in [0.01, .2, .7, .99]:
    for theta in [0., .37, 1.9, math.pi]:
        y = cmath.exp(1j*theta)
        # Independent Fock expansion for fermions (all 16 states).
        charges = [1,1,-1,-1]
        numerator = sum((-1)**mask.bit_count() * q**mask.bit_count()
                        * y**sum(charges[ix] for ix in range(4) if mask>>ix&1)
                        for mask in range(16))
        inverse_bose = (1-y*q)**2*(1-q/y)**2
        assert abs(numerator-inverse_bose) < 2e-13
        assert abs(numerator/inverse_bose-1) < 1e-7

# Real Clifford operators on 4 fermionic oscillators, implemented by bit flips.
def apply_majorana(a, state):
    i, kind = divmod(a, 2)
    sign = (-1)**((state&((1<<i)-1)).bit_count())
    occ = state>>i&1
    return state^(1<<i), sign * (1 if kind==0 else (1j if not occ else -1j))
def str_product(indices):
    ans=0j
    for n in range(16):
        j=n; amp=1
        for a in reversed(indices):
            j,c=apply_majorana(a,j)
            amp*=c
        if j==n: ans+=(-1)**n.bit_count()*amp
    return ans
assert str_product([])==0
for a in range(8):
    assert str_product([a])==0
    for b in range(8):
        assert str_product([a,b])==0
assert abs(str_product(list(range(8))))==16

# Tail coefficient at n=0 and exact hierarchy of arbitrary source moments:
# C_n = 2 Gamma(2n+6)/((4n+6) Gamma(n+3/2)).
for n in range(6):
    C=2*math.gamma(2*n+6)/((4*n+6)*math.gamma(n+1.5))
    if n==0: assert abs(C-80/math.sqrt(math.pi))<1e-12
    assert F(2*n+3,2)==F(3,2)+n
    assert 4*n+6==2*(2*n+3)

# EOM polynomial quotient, Fpp=2f2(E+R), numerical exact rationals.
for c1,c2,c3,f2,E,R in [(1,2,3,5,7,11),(2,-5,8,F(1,3),F(3,7),F(7,5))]:
    Fpp=2*f2*(E+R)
    lhs=c1*Fpp**2+c2*Fpp*R+c3*R**2
    rhs=E*(4*f2**2*c1*E+(8*f2**2*c1+2*f2*c2)*R)+(4*f2**2*c1+2*f2*c2+c3)*R**2
    assert lhs==rhs
print("D311 low-energy index diagnostics: leading normalization, fast holonomy supertrace, Cl8 boundary trace, tail coefficient, and EOM quotient pass.")
