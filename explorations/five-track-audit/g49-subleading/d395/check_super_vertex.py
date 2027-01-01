#!/usr/bin/env python3
"""Independent separated-cylinder grade and finite-contact tests (D395).
The checks concern the indicated geometric pole class and a mathematical
contact model. They do not evaluate off-shell string vertices.
"""
import itertools
from fractions import Fraction as F
from math import comb
import sympy as sp

# 1. Light connected coefficient exponent from scalar cylinder translated
# by bilinear of lambda of degree two divided by the flux. x is one normal
# component and z stands for the bilinear. The radial dimensional homogeneity
# is unchanged by the full six-dimensional multi-index derivative.
x,J,z=sp.symbols("x J z", nonzero=True)
for k in range(1,5):
    for m in range(5):
        j=2*k-m
        if j<0:
            continue
        derivative=sp.diff(x**(-4*k),x,m)/sp.factorial(m)/k
        exponent=-2*j-3*m
        assert sp.simplify(derivative*x**(-exponent)).free_symbols==set()
print("Light cylinder homogeneity passed: x^(-2j-3m), h^(-j-3*l/4), l=2m.")

# 2. Any product of homogeneous leading blocks plus one bounded mismatch
# block is bounded by the sum of the remaining light exponents. j0>=1 for a
# difference between dressed and undressed photons in a common vacuum.
def cost(j,l):
    return F(j)+F(3*l,4)
for n in (1,2):
    Jtotal=2*n
    for j0 in range(1,Jtotal+1):
        for l0 in range(9):
            # test *all* possible splits of the remainder into two leading
            # groups; arbitrary partitions follow by additivity.
            for j1 in range(Jtotal-j0+1):
                for l1 in range(8-l0+1):
                    j2,l2=Jtotal-j0-j1,8-l0-l1
                    assert cost(Jtotal,8)-cost(j1,l1)-cost(j2,l2)==cost(j0,l0)
            if (j0,l0)==(1,0):
                assert cost(j0,l0)==1
            else:
                assert cost(j0,l0)>1
print("All split tests passed: sole analytic linear-h danger has one photon and zero lambda.")

# SU(4) singlet character in exterior powers of (2,4). Four theta weights
# in the SU(4) fundamental, and SU(2)_L weight +-1. Extract SU4 singlet by
# Weyl denominator; no numerical integration or assuming a character.
from collections import Counter
fw=[(1,0,0),(-1,1,0),(0,-1,1),(0,0,-1)]
wts=[(s,)+w for s in (-1,1) for w in fw]
root=[(2,-1,0),(-1,2,-1),(0,-1,2),(1,1,-1),(-1,1,1),(1,0,1)]
den={(0,0,0):1}
for r in root:
    d=Counter(den)
    for w,c in den.items():
        d[tuple(a+b for a,b in zip(w,r))]-=c
    den=dict(d)
actual={}
for ntheta in range(9):
    chars=Counter(tuple(map(sum,zip(*c))) if c else (0,0,0,0)
                  for c in itertools.combinations(wts,ntheta))
    out=Counter()
    for (s,*w),c in chars.items():
        out[s]+=c*den.get(tuple(-a for a in w),0)
    actual[ntheta]={k:v for k,v in out.items() if v}
assert actual=={0:{0:1},1:{},2:{},3:{},4:{-4:1,-2:1,0:1,2:1,4:1},5:{},6:{},7:{},8:{0:1}}
# For a single net null external momentum every dotted spinor is the same
# tilde-lambda, so a dotted pair cannot be contracted into a scalar.
# No momentum insertion is then possible. A bare photon F of spin 1
# either dotted or undotted cannot form singlet with theta^0,4,8.
for ntheta in (0,4,8):
    c=actual[ntheta]
    prod=Counter()
    for s,mult in c.items():
        for p in (-2,0,2):
            prod[s+p]+=mult
    assert prod[0]-prod[2]==0
print("Single-photon, zero-lambda contact excluded at ordinary local on-shell momentum; theta^4 is spin 2.")

# 3. A positive closed-channel stub gives analytic normal-position kernel.
# Entire no-pole Fourier term with zero stub can nevertheless create h^-1.
s,h,s0,Q=sp.symbols("s h s0 Q", positive=True)
# Without (4*pi)^-3, the 6D heat kernel weighted by s.
primitive=4*sp.exp(-h/(4*s))/h
assert sp.simplify(sp.diff(primitive,s)-s**-2*sp.exp(-h/(4*s)))==0
K0=4*sp.exp(-h/4)/h
Kstub=4*(sp.exp(-h/4)-sp.exp(-h/(4*s0)))/h
assert sp.limit(h*K0,h,0)==4
assert sp.simplify(sp.limit(Kstub,h,0)-(1/s0-1))==0
fourier=(1-(1+Q)*sp.exp(-Q))/Q**2
assert sp.limit(fourier,Q,0)==sp.Rational(1,2)
assert sp.series(fourier,Q,0,4).removeO()==sp.Rational(1,2)-Q/3+Q**2/8-Q**3/30

# Independent integrals at finite h; compare exact primitive via quadrature.
import mpmath as mp
mp.mp.dps=30
for hh in (mp.mpf("0.01"),mp.mpf("0.3"),mp.mpf("4")):
    a=mp.quad(lambda ss:ss**-2*mp.exp(-hh/(4*ss)),[0,1])
    b=4*mp.exp(-hh/4)/hh
    assert abs(a-b)<mp.mpf("1e-23")
    a=mp.quad(lambda ss:ss**-2*mp.exp(-hh/(4*ss)),[mp.mpf("0.17"),1])
    b=4*(mp.exp(-hh/4)-mp.exp(-hh/(4*mp.mpf("0.17"))))/hh
    assert abs(a-b)<mp.mpf("1e-23")
# Two-photon lambda^0 defect K0 times remaining light exponent produces
# exactly relative h, but a stubbed defect starts at h^2.
for n in (1,2):
    lead=h**(-6-2*n)
    remain=h**(-6-2*(n-1))
    assert sp.limit(K0*remain/lead/h,h,0)==4
    assert sp.limit(Kstub*remain/lead/h,h,0)==0
print("Entire Fourier contact: no pole but relative h correction; fixed stub excludes it.")
print("All checks passed. No microscopic claim.")
