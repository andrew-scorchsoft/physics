#!/usr/bin/env python3
"""Exact duality normalisation; numerical checks of compact restricted kernels.
No assertion of the full marked quantum-string amplitude.
"""
import sympy as s
import mpmath as mp
import numpy as np
from scipy.special import kv
from scipy.integrate import quad

rho, ls, g, h, j = s.symbols('rho ls g h j', positive=True)
RA=ls/rho; gA=g/rho; L=2*s.pi*RA
assert s.simplify(L/(gA*ls))==2*s.pi/g
T4=1/((2*s.pi)**4*gA*ls**5); T3=1/((2*s.pi)**3*g*ls**4)
assert s.simplify(L*T4-T3)==0
G5=(2*s.pi)**2*gA*ls
assert s.simplify(G5/L)==2*s.pi*g
G1=gA/((2*s.pi)**2*ls**3)
assert s.simplify(G1/L)==g/((2*s.pi)**3*ls**4)
R11=gA*ls; lp=(gA*ls**3)**s.Rational(1,3)
assert s.simplify(RA/R11)==1/g
assert s.simplify(RA*R11/lp**2)==g**s.Rational(1,3)/rho**s.Rational(4,3)
print('T dual circle/charge, tension, abelian Maxwell and QM normalisations pass')
mp.mp.dps=55

def log_D(u,r,a):
    return mp.log(mp.cosh(2*mp.pi*mp.sqrt(u)/r)-mp.cos(2*mp.pi*a))
def full(u,J,r,a=mp.mpf(0)):
    assert u>abs(J)
    return 2*log_D(u,r,a)-log_D(u+J,r,a)-log_D(u-J,r,a)
def light(h,J): return -mp.log1p(-(J/h)**2)

def tail(u,J,r,a=mp.mpf(0)):
    return full(u,J,r,a)-light(u+(r*a)**2,J)
for r in map(mp.mpf,['.35','1.0','2.4']):
    for a in map(mp.mpf,['0','.13','-.17']):
        u=mp.mpf('.003'); J=mp.mpf('.001')
        trunc = mp.fsum(-mp.log1p(-(J/(u+r*r*(n+a)**2))**2) for n in range(-250,251) if n)
        assert abs(trunc-tail(u,J,r,a)) < 3*J**2/r**4/mp.mpf(250)**3
print('Compact KK product equals shifted infinite determinant')
for eps in map(mp.mpf,['1e-2','1e-3','1e-4','1e-5']):
    j0=mp.mpf('.6'); r=mp.mpf('.71'); u=eps
    corr=tail(u,j0*u,r)
    expected=mp.pi**4/45*j0**2*u**2/r**4
    print('h=',mp.nstr(u,4),'fixed-rho tail/leading',mp.nstr(corr/expected,12))
    assert abs(corr/expected-1)<mp.mpf('.08')
# varying compactification along small-coupling path rho=g^(1/8) generates half-order
for g0 in map(mp.mpf,['1e-4','1e-8','1e-12','1e-16']):
    u=mp.sqrt(g0); r=g0**mp.mpf('.125'); j0=mp.mpf('.6')
    ratio=tail(u,j0*u,r)/u/(mp.pi**4/45*j0**2)
    print('g=',mp.nstr(g0,4),'path rho=g^(1/8) tail/sqrt(g) divided by coeff',mp.nstr(ratio,12))
    assert abs(ratio-1)<.2
# fixed-rho massive Schwinger integral: exact Bessel representation for three proper-time powers
for nu in [-2.,-.5,0.,.5,2.5]:
    # scaled t=(b/a)^(1/2) exp(v), integral / (sqrt(b/a))^nu exp(-2sqrt(ab))
    A=3.7; B=1.1; z=2*np.sqrt(A*B)
    direct=quad(lambda v: np.exp(nu*v-z*(np.cosh(v)-1)),-7,7,epsabs=1e-13)[0]
    bessel=2*np.exp(z)*kv(nu,z)
    assert abs(direct/bessel-1)<1e-11
print('Schwinger particle-loop Bessel integral matches numerical quadrature')
# D345 geometric I(h): group (n,m) pairs in exact Bessel sum over integer k=nm
# This is the one connected scalar before BV physical-source matching.
def scalar_I(x,zmax=75):
    N=int(np.ceil((zmax/(4*np.pi*np.sqrt(x)))**2)); N=max(1,N)
    dodd=np.zeros(N+1)
    for d in range(1,N+1,2): dodd[d::d]+=d
    k=np.arange(1,N+1,dtype=float)
    return (4/x)*np.dot(k**3*dodd[1:],kv(2,4*np.pi*np.sqrt(k*x)))
A_geo=15/(128*np.pi**8)
for x in [.02,.04,.08]:
    ratio=scalar_I(x)*x**6/A_geo
    print('D345 connected scalar h=',x,'I h^6/A=',ratio)
    assert abs(ratio-1)<.003
# Compare compact images to uniform small-h limit, with radius not taken to zero.
for r in [.2,.5,1.]:
    vals=[]
    for u in [.00002,.00001]:
        # sum all images except n=0. At rho>0 tail decays rapidly in this kernel.
        C=2*sum(scalar_I(u+(r*n)**2) for n in range(1,31))
        vals.append(C)
    assert abs(vals[0]/vals[1]-1)<.005
    print('D345 compact nonzero image analytic control rho=',r,'finite h->0 remainder approx',vals[-1])
print('All D358 D0/D4 benchmark checks pass (conditional restricted kernels only).')
# The formal M5 bubble's scalar winding integral: factor 1/d is kinematic.
for rn, rr in [(1.2,.9),(2.1,.4)]:
    for n in [1,2,3]:
        for d in [1,2,4]:
            A=(n/rn)**2; B=(np.pi*rr*d)**2; z=2*np.sqrt(A*B)
            # Integrate in v=log(T/sqrt(B/A)); multiply e^z to avoid underflow.
            val=rr*np.sqrt(np.pi)*(B/A)**(-.25)*quad(lambda v: np.exp(-.5*v-z*(np.cosh(v)-1)),-8,8,epsabs=1e-13)[0]
            assert abs(val*d-1)<1e-11
for k in range(1,51):
    ds=[d for d in range(1,k+1) if k%d==0]
    signed_pairs=[(n,d) for n in range(-k,k+1) for d in range(-k,k+1) if n*d==k]
    assert s.simplify(sum(s.Rational(1,abs(d)) for n,d in signed_pairs)/2-sum(s.Rational(1,d) for d in ds))==0
print('Winding-integral factor 1/d and charge-k signed divisor sum checked.')
