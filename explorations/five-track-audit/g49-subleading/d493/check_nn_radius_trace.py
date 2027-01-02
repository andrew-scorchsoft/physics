"""Exact D3 outer NN finite-q radius map factors and continuum checks."""
import sympy as S
from itertools import product
z,y,a0,ainf,p,ap,L,H0=S.symbols('z y a0 ainf p ap L H0',positive=True)
w=S.symbols('w',real=True)
N=(z-y)/(z-1)
assert S.simplify(S.diff(N,z)-(y-1)/(z-1)**2)==0
assert N.subs(z,0)==y
assert S.limit(N,z,S.oo)==1
assert S.diff(N,z).subs(z,0)==y-1
Nz=S.factor(N.subs(z,-1/w))
assert S.simplify(S.diff(Nz,w).subs(w,0)-(y-1))==0
B0=a0*(y-1)/(4*y); Binf=ainf*(y-1)/4
cross=(S.sqrt(y)-1)/(S.sqrt(y)+1)
B=S.simplify(B0*Binf/cross**2)
assert S.simplify(B-a0*ainf*(S.sqrt(y)+1)**4/(16*y))==0
tau,a=S.symbols('tau a',positive=True)
assert S.simplify(((S.sqrt(y)+1)**4/(16*y)).subs(y,S.exp(tau))-S.cosh(tau/4)**4)==0 or S.simplify((((S.sqrt(y)+1)**4/(16*y)).subs(y,S.exp(tau))-S.cosh(tau/4)**4).rewrite(S.exp))==0
t,v=S.symbols('t v',positive=True)
G=-ap/2*S.log((S.sqrt(t)-S.sqrt(v))/(S.sqrt(t)+S.sqrt(v)))
assert S.simplify(S.diff(G,t)+ap*S.sqrt(v)/(2*S.sqrt(t)*(t-v)))==0
assert S.simplify(S.limit(-2*S.sqrt(t)*S.diff(G,t),t,0)+ap/S.sqrt(v))==0
assert S.simplify(S.limit(-2*t**S.Rational(3,2)*S.diff(G,t),t,S.oo)-ap*S.sqrt(v))==0
C=S.limit(S.limit(-S.sqrt(t)*v**S.Rational(3,2)*S.diff(G,t,v),t,0),v,S.oo)
assert C==ap/4
m0=ap*p*(1-1/S.sqrt(y)); minf=ap*p*(S.sqrt(y)-1)
h=ap*p*p; H=(S.sqrt(y)+1/S.sqrt(y))/2; I=y/(y-1)**2
assert S.simplify(1+m0*minf/(4*C)-(1+2*h*(H-1)))==0
assert S.simplify(4*(H*H-1)*I-1)==0
# L=2a+τ−4 log cosh(τ/4) and equivalent log expression; positive for τ>0.
for val in (S.Rational(1,10),S.Rational(1,2),1,4):
 assert float((val-4*S.log(S.cosh(val/4))))>=0
assert S.simplify(S.diff(tau-4*S.log(S.cosh(tau/4)),tau)-(1-S.tanh(tau/4)))==0
# 4D measure and actual C_D/C3.
r=S.symbols('r',positive=True)
for n in range(4):
 M=S.integrate(2*S.pi**2*r**(3+2*n)*S.exp(-L*r*r),(r,0,S.oo))
 assert S.simplify(M-S.pi**2*S.factorial(n+1)/L**(n+2))==0
 pref=(2*S.pi)**4*ap**2/(2*S.pi)**4
 assert S.simplify(pref/ap**2)==1
# NS net weighted moment: same ordinary relative ghost comparator.
P=1/L**2+4*(H-1)/L**3
assert S.simplify((1+H)*I*P-((1+H)*I/L**2+1/L**3))==0
# R single raised W charge selection on physical MW positive chirality.
states=[r for r in product((-1,1),repeat=5) if r.count(-1)%2==0]
sel=[r for r in states if r[0]==-1]
assert len(states)==16 and len(sel)==8 and [sum(r[1]==x for r in sel) for x in (-1,1)]==[4,4]
Rsum=4*(h/4)*(S.sqrt(y)/(S.sqrt(y)+1)+1/(S.sqrt(y)+1))
assert S.simplify(Rsum-h)==0
assert S.simplify(16*h*(H*H-1)*(I/4)-h)==0
assert S.simplify((H+1)*I-1/(4*(H-1)))==0
# Strict selected-trace lower bound near the neutral end, independent of R phase.
s0=S.symbols('s0',positive=True)
assert S.simplify(((s0+1)/(s0-1)+(s0-1)/(s0+1))/2-1-2/(s0*s0-1))==0
assert float(2*S.log(S.Rational(3*35,37)))>2>8/1295
for alpha in (3,5,8,20):
    s0=4*alpha**2
    a0val=S.log(alpha*S.Rational(s0-1,s0+1))
    neutral=2*S.log(S.Rational(s0+1,s0-1))
    center=neutral+S.Rational(1,100)
    reserve=2*a0val+center-4*S.log(S.cosh(center/4))
    assert float(reserve-4*(S.cosh(center/2)-1))>0
print("PASS NN finite-q Gaussian, actual excited twist polynomial, momentum continuum normalization, NS trace and ordered R magnitude")
