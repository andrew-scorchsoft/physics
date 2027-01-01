#!/usr/bin/env python3
"""Exact classical endpoint arithmetic, not a check of the microscopic amplitude."""
import sympy as s

f,h1,h2,r,g,N,ap=s.symbols('f h1 h2 r g N ap',positive=True)
b1,b2,t,u=s.symbols('b1 b2 t u',real=True)
pi=s.pi
k=s.symbols('k',positive=True)
kap2=64*pi**7*g**2*ap**4
T3=1/(8*pi**3*g*ap**2)
ein=[f**(-s.Rational(1,2))*h1]*2+[f**(-s.Rational(1,2))*h2]*2+[f**s.Rational(1,2)]*6
ein=[v*(h1*h2)**(-s.Rational(1,4)) for v in ein]
sqrtg=s.simplify(s.sqrt(s.prod(ein)))
assert s.simplify(sqrtg/ein[4])==1
assert s.simplify(sqrtg/ein[0]-f/h1)==0
assert s.simplify(sqrtg/ein[2]-f/h2)==0
c1,c2=s.symbols('c1 c2',positive=True)
L4=4*pi*g*N*ap**2/(c1*c2)
q=s.simplify(4*s.I*pi**3*g*b1*c1*b2*c2*L4/(2*kap2))
assert q==s.I*N*b1*b2/(8*pi**3*ap**2)
assert s.diff(q.subs({b1:t*b1,b2:t*b2}),t,4)==0

# Angular averaged radial insertion (after shell integration).
a,b=s.symbols('a b',positive=True)
res=s.integrate(r/a**4/b**4,(r,0,a))+s.integrate(r/r**4/b**4,(r,a,b))+s.integrate(r/r**8,(r,b,s.oo))
assert s.simplify(res-(1/a**2/b**4-1/(3*b**6)))==0
assert s.limit(res,a,0,dir='+')==s.oo

# Independently derive the weak-field probe using the exact source action.
H=s.symbols('H', positive=True)
L=s.sqrt((1+t**2*b1**2/H)*(1+t**2*b2**2/H))-(1/H-1)*t**2*b1*b2
series=s.series(s.diff(L,H).subs(H,1),t,0,6).removeO().expand()
assert s.simplify(series-(-t**2*(b1-b2)**2/2+t**4*(b1**2-b2**2)**2/4))==0
# Verify no force at any H for equal flux without needing a square-root simplification.
selfdual=s.sqrt((1+t**2*b1**2/H)**2)-(1/H-1)*t**2*b1**2
assert s.simplify(selfdual-(1+t**2*b1**2))==0
Omega9=pi**5/12
Q=s.simplify(4*pi*kap2*k/(8*Omega9*g))
assert Q==384*pi**3*k*g*ap**4
d=s.symbols('d',positive=True)
longitudinal=s.integrate(2*pi**2*r**3/(r**2+d**2)**4,(r,0,s.oo))
assert longitudinal==pi**2/(6*d**4)
assert s.simplify(Q*longitudinal/2)==32*pi**5*k*g*ap**4/d**4
assert s.simplify(-Q*longitudinal/(4*T3))==-128*pi**8*k*g**2*ap**6/d**4

y,M=s.symbols('y M',positive=True)
for coeff,power in [(g*ap**4,8),(g**2*ap**6,12)]:
    assert s.simplify(coeff.subs({g:1/y,ap:s.sqrt(y)/M**2}))==y/M**power
print('PASS: two-angle normal density, induced charge, separated Green insertion, exact probe BPS locus, quadratic and quartic normalization')
