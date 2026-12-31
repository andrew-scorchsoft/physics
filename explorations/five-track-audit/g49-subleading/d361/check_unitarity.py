#!/usr/bin/env python3
"""Exact arithmetic for D361 charge-resolved optical theorem and countermodels."""
import sympy as S
import random

I = S.I
r,h,kappa,z,k = S.symbols('r h kappa z k', real=True)
A = 1+kappa*h
# Fourier cos theta = (z+z^{-1})/2. z represents phase, not real analyticity.
cos = (z+1/z)/2
F = lambda K: 4*K**2/(1+K**2)
f = F(k)
p = S.Rational(1,2)
f0 = f.subs(k,p)
f1 = S.diff(f,k).subs(k,p)
f2 = S.diff(f,k,2).subs(k,p)
assert (f0,f1,f2)==(S.Rational(4,5),S.Rational(64,25),S.Rational(128,125))
# Real K, S-matrix and T: S=1+iT, S^*S=1.
T=2*k/(1-I*k)
assert S.simplify((1+I*T)*(1-I*S.conjugate(T)))==1
assert S.simplify(2*S.im(T)-T*S.conjugate(T))==0
# Cancel neutral r^2 absorption exactly, while arbitrary r*h first charge shift.
N=-f2*A**2/(4*f1)
assert S.simplify(N+A**2/10)==0
series = S.expand(f0 + r*f1*A*cos + r**2*(f1*N + f2*A**2*cos**2/2))
neutral=S.expand(series).coeff(z,0)
charge1=S.expand(series).coeff(z,1)
assert neutral==f0
assert S.simplify(charge1-r*S.Rational(32,25)*A)==0
# Full exact inverse Cayley construction with fixed all-order neutral density.
R = S.symbols('R', positive=True)
K2 = R/(4-R)
assert S.simplify(4*K2/(1+K2)-R)==0
# A two-resonance crossing-symmetric spectral model: fixed constant F^4,
# varying D^4F^4 charge-1 half-order, fixed full zero mode.
s,t,u = S.symbols('s t u')
P=[S.Integer(3),S.Integer(3)]
b=[S.Integer(1),S.Integer(-2)]
m=[S.Integer(1),S.Integer(2)] # mass squared
w=[P[i]+2*r*b[i]*A*cos for i in range(2)]
C0=3*sum(wi/mi for wi,mi in zip(w,m))
C1=sum(wi/mi**2 for wi,mi in zip(w,m))
C2=sum(wi/mi**3 for wi,mi in zip(w,m))
assert S.simplify(C0-S.Rational(27,2))==0
assert S.expand(C1*(s+t+u)).subs(u,-s-t).expand()==0
assert S.expand(C2).coeff(z,0)==S.Rational(27,8)
assert S.simplify(S.expand(C2).coeff(z,1)-3*r*A/4)==0
# Positive weights uniformly at all phases for |r A|<3/4; exact rational endpoints
for rr in [S.Rational(1,100),S.Rational(1,10)]:
 for aa in [S.Rational(1,2),S.Integer(-2),S.Integer(2)]:
  assert all(wi.subs({r:rr,kappa:1,h:aa-1,z:phase})>0 for wi in w for phase in (1,-1))
# Bulk continuum radial integral and discontinuity (cut measure, no extra 2pi conventions).
q,L,Q2 = S.symbols('q L Q2', positive=True)
rad=S.integrate(q**5/(q*q+Q2),(q,0,L))
expect=(L**4/2-Q2*L**2+Q2**2*S.log((L**2+Q2)/Q2))/2
assert S.simplify(rad-expect)==0
# Projected Gram bound: independent rational tests, extremizer and no-neutral-bound example.
random.seed(20261231)
dot=lambda a,b: sum(x*y for x,y in zip(a,b))
for trial in range(1000):
 v=[S.Integer(random.randrange(-4,5)) for _ in range(6)]
 B=[S.Integer(random.randrange(-4,5)) for _ in range(6)]
 C=[S.Integer(random.randrange(-4,5)) for _ in range(6)]
 vv=dot(v,v); D=dot(B,B); E=dot(C,C); d=2*dot(B,C); h0=dot(v,B); h1=dot(v,C)
 if D==0: continue
 lhs=(h1-h0*d/(2*D))**2
 rhs=(vv-h0*h0/D)*(E-d*d/(4*D))
 assert lhs<=rhs
# Exact saturation, vectors chosen with transverse pieces proportional.
v=[S.Integer(i) for i in (3,4)]; B=[S.Integer(i) for i in (1,0)]; C=[S.Integer(i) for i in (2,5)]
D=dot(B,B); d=2*dot(B,C); E=dot(C,C); h0=dot(v,B); h1=dot(v,C)
assert (h1-h0*d/(2*D))**2 == (dot(v,v)-h0*h0/D)*(E-d*d/(4*D))
# Leading coefficient and neutral norm derivative fixed; arbitrary real half shift.
P1=[S.Integer(1),S.Integer(0)]; B0=[S.Integer(0),S.Integer(1)]; Bhalf=[kappa,S.Integer(0)]
assert dot(B0,Bhalf)==0 and dot(P1,Bhalf)==kappa
print('PASS: exact Cayley optical theorem, fixed neutral mode, arbitrary first-charge half-order, crossing pole moments, transverse six-momentum integral, 1000 projected Gram tests and sharpness.')
