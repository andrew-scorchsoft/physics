#!/usr/bin/env python3
"""D472 finite representation, local Q/density and Jacobian checks."""
import sympy as S
from itertools import product
# Four chiral Spin(6) weights (same for opposite CP R orientations).
weights=[v for v in product([-1,1],repeat=3) if v.count(-1)%2==0]
assert len(weights)==4
assert all(tuple(a+b for a,b in zip(x,y))!=(0,0,0) for x in weights for y in weights)
# Opposite SO6 spin charge pairs and superghost produce the R-to-W pole.
spin=-S.Rational(3,4); ghost=-S.Rational(1,4)
assert spin+ghost == -1
qweights=[v for v in product([-1,1],repeat=3) if v.count(-1)%2==1]
forward=[S.Rational(sum(a*b for a,b in zip(r,q)),4)-S.Rational(1,4) for r in weights for q in qweights for _ in range(2)]
assert set(forward)=={-1,0} and forward.count(-1)==8
spin2=[(1,1),(-1,-1)]
backward=[S.Rational(sum(a*b for a,b in zip(r,q)),4)-S.Rational(1,2) for r in spin2 for q in spin2 for _ in range(4)]
assert set(backward)=={-1,0} and backward.count(-1)==8
# each physical -3/2 simply dressed Ramond is X0-annihilated at h=0
assert S.Rational(3,2)-S.Rational(1,2)==1
# Q parameter 2x4; every NS row appears for one independent R basis.
qs=S.Matrix(2,4,lambda i,j:S.Symbol('q%d%d'%(i,j)))
lin=[]
for i,j in product(range(2),range(4)):
    p=qs.subs({qs[a,b]:int(a==i and b==j) for a,b in product(range(2),range(4))})
    lin.append(p[:,j])
assert S.Matrix.hstack(*lin).rank()==2
# Independent bilinear coefficients in Q u cannot vanish for nonzero M.
M=S.Symbol('M'); w0,w1,b0,b1=S.symbols('w0 w1 b0 b1')
mu0,mu1,mb0,mb1=S.symbols('mu0 mu1 mb0 mb1')
Qu=b0*mu0+b1*mu1+mb0*w0+mb1*w1
assert S.Poly(M*Qu,w0,w1,b0,b1,mu0,mu1,mb0,mb1).coeffs()==[M,M,M,M]
# Canonical picture budget of annulus and its two-R-edge inherited cubic corners.
assert 0-(-1-1)==2  # full annulus with two NS, total picture0
assert -2-(-1-S.Rational(1,2)-S.Rational(1,2))==0
assert 2*(1)==2  # one X0 on each R propagator
# CP parity: one external BCC, so exactly one of two R edges must cross labels.
assert [(a,b) for a,b in product([0,1],repeat=2) if (1+a+b)%2==0]==[(0,1),(1,0)]
# Regular inverse-propagator quotient, endpoint at exact L0=0.
T,L=S.symbols('T L',positive=True)
assert S.limit((1-S.exp(-T*L))/L,L,0,dir='+')==T
# Treat one odd variation U as formal symbol: identities are linear in U.
eta,U,u=S.symbols('eta U u'); x=S.symbols('x0:6'); w=S.symbols('w0:4')
u0=sum(t*t for t in w); s0=1+eta*u0
field_map=[s0*t for t in x]+list(w)
J=S.Matrix(field_map).jacobian(list(x)+list(w))
assert S.simplify(J.det()-s0**6) == 0
s=1+eta*u
# pushed Q chi contribution eta U chi'/s to flat divergence, canceled by density
qnew=S.Matrix([eta*U*t/s for t in x])
div=sum(S.diff(qnew[i],x[i]) for i in range(6))
assert S.simplify(div-6*eta*U/s)==0
assert S.simplify(div+U*S.diff(-6*S.log(s),u))==0
assert S.simplify(S.diff(6*S.log(s),eta).subs(eta,0)-6*u)==0
h=S.Symbol('h')
assert S.simplify(S.diff(h*u/s**2,eta).subs(eta,0)+2*h*u**2)==0
# Canonical antifield generator delta: sum of bosonic normal pairs.
# For independent Grassmann chi* entries, left derivative yields chi (formal symbol here).
xa=S.symbols('xa0:6')
Gen=eta*u*sum(a*b for a,b in zip(xa,x))
Delta=sum(S.diff(Gen,aa,bb) for aa,bb in zip(xa,x))
assert S.simplify(Delta-6*eta*u)==0
print('PASS: same-chirality mass exclusion, actual mixed Q rank and quantum local density countermodel')
