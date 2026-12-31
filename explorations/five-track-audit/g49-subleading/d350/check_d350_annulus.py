#!/usr/bin/env python3
"""Check the single horizontal NS ground-sew component, not full MSV vertex."""
import sympy as s
from itertools import product
R=s.Rational
A=s.Matrix([1,-1,1,1,-1])/2
B=s.Matrix([-1,1,1,-1,1])/2
e=s.eye(5)[:,2]
C=B-e
assert C==-A and A+B==e
z,u,v,d=s.symbols('z u v delta', nonzero=True)
rs=[s.Matrix([1,-1,0,0,0])/2,s.Matrix([-1,1,0,0,0])/2]
# Bosonized ordered charge cocycle: product phases relative to normalized
# separated conjugate pairs; cross-terms vanish by pair charge neutrality.
def b(x,y): return sum(x[i]*y[j] for i in range(5) for j in range(i))
def cocycle_exponent(seq): return sum(b(x,y) for i,x in enumerate(seq) for y in seq[i+1:])
parts=[]
for r in rs:
    assert cocycle_exponent([r,C,A,-r])==b(r,-r)+b(C,A)
    power=A.dot(r)-R(1,2)
    assert power in (0,-1)
    parts.append((z/u)**power/(z-u))
K=s.factor(sum(parts));assert s.simplify(K-(z+u)/(z*(z-u)))==0
assert s.diff(1/(u-v),v)==1/(u-v)**2
# v arc symmetric puncture excision; FP gives 1/u.
prim=1/(u-v)
integ=prim.subs(v,u-d)-0+prim.subs(v,0)-prim.subs(v,u+d)
assert s.simplify(integ-2/d-1/u)==0
p=(s.log(-u)-2*s.log(z-u))/z
assert s.simplify(s.diff(p,u)-K/u)==0
# ghost/picture counts; disk N=1, M=4; one closed RNS parameter,
# one open NS displacement, one open R lambda, two same-sector ends.
dim=-6+3+2+4;assert dim==3
assert 1+1+1+3-dim==3
assert -R(3,2)-1-R(1,2)-2+3==-2
assert -R(3,2)-1-R(1,2)-1+2==-2
# leading ground determinant at positive separation is not equal-dimension
# trace of physical fields. Its derivative cancels after weights.
h=s.symbols('h',positive=True)
assert s.diff(4*s.log(2*s.sqrt(h))-2*s.log(h),h)==0
print('Canonical chiral NS horizontal matter, relative spin phases, v/u boundary primitives, picture/ghost count and free weighted derivative pass.')
# endpoint finite primitive with symmetric u cut and continuous z angle
Rmax=s.symbols('Rmax',positive=True)
I=(s.log(1/Rmax)-2*s.log(z+1/Rmax)-s.log(Rmax)+2*s.log(z+Rmax))/z
# Independent numerical finite-cut convergence at points on both arcs.
import mpmath as mp
mp.mp.dps=40
for theta in [mp.pi/5, mp.pi/2, -mp.pi/3]:
    zz=mp.exp(mp.j*theta); RR=mp.mpf('100000000')
    exact=(mp.log(1/RR)-2*mp.log(zz+1/RR)-mp.log(RR)+2*mp.log(zz+RR))/zz
    assert abs(exact+2*mp.log(zz)/zz)<mp.mpf('1e-7')
phi=s.symbols('phi',real=True)
assert s.integrate(-2*s.I*phi*s.I,(phi,0,s.pi))==s.pi**2
assert s.integrate(-2*(-s.I*phi)*(-s.I),(phi,0,s.pi))==s.pi**2
q,ap,am,bp,bm=s.symbols('q ap am bp bm', nonzero=True)
for a,b in [(ap,bp),(am,bm)]:
    assert s.limit(1/(a*q+b*q*q)-1/(a*q),q,0)==-b/a**2
assert s.simplify((-bp/ap**2-bm/am**2).subs({am:ap,bm:-bp}))==0
print('Symmetric sequential arc finite parts and reflected plumbing quadratic shift pass.')
