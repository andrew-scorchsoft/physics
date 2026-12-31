"""Exact arithmetic of weighted criterion and independent numerical regulator check."""
from fractions import Fraction as F
from math import sqrt, pi
from scipy.integrate import quad
from scipy.special import gamma
import sympy as sp

# Pfaffian of the independent 4x4 linear pencil toy
x,y,h=sp.symbols("x y h")
assert sp.expand(y*y-x*(-h*x)) == y*y+h*x*x
# D307's weighted threshold; test every deletion, not only maximal d.
cases=0
for r in (F(0), F(1,4), F(49,100)):
    for p in range(31):
        for q in range(31):
            m=p+q-1
            if m<0 or (p,q)==(1,0): continue
            alpha,D=8*m+6*q,8*m+8*q
            assert F(alpha,2)-(1+r)*D/4 == (2-2*r)*m+(1-2*r)*q
            for d in range(1,D+1):
                assert min((1-r/2)*d/2, F(alpha,2)-(1+r)*d/4)>0
                cases+=1
    for q in range(2,61):
        alpha,D=14*(q-1),16*(q-1)
        assert F(alpha,2)-(1+r)*D/4==(3-4*r)*(q-1)
        for d in range(1,D+1):
            assert min((1-r/2)*d/2, F(alpha,2)-(1+r)*d/4)>0
            cases+=1
assert F(6,2)-(1+F(1,2))*8/4==0
print(f"positive margins checked in {cases:,} deletion cases; r=1/2 is borderline")
# Independent 1D integration: perform the x Gaussian first; substitute y=sqrt(h)*t in the extra part.
from math import exp
for hh in (0.1,0.01,0.001,0.0001,0.00001):
    base=2*sqrt(pi)*quad(lambda y: y*y/sqrt(y*y+hh)*exp(-y**4-hh*y*y),0,10,epsabs=1e-11)[0]
    extra=sqrt(pi)*quad(lambda t: exp(-hh**2*(t**4+t*t))/(1+t*t)**1.5,0,float('inf'),epsabs=1e-11)[0]
    print(f"h={hh:g}: base={base:.10f} extra={extra:.10f} total={base+extra:.10f}")
assert abs(base-pi/2)<1e-3 and abs(extra-sqrt(pi))<1e-3
print(f"exact limits base={pi/2:.10f} extra={sqrt(pi):.10f} total={pi/2+sqrt(pi):.10f}")
g2=2*sqrt(pi)*gamma(0.5)/8
assert abs(g2-pi/4)<1e-14
print(f"normal-form extra gamma integral={g2:.10f}, total={pi/2+g2:.10f}")
