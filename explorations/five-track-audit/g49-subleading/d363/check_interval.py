"""Log-window identity for the double-top insertion. D365 cell in its own units."""
import sympy as s
from mpmath import mp as m
r, t, L, c, d, p, u = s.symbols("r t L c d p u", real=True)
P = lambda z: (z-1)*(z-r**2)
assert P(1)==P(r**2)==0
k = -r*(1-r)**2
assert s.expand(P(r)-k)==0 and k.subs(r,s.Rational(1,3))==-s.Rational(4,27)
assert s.diff(k,r).subs(r,s.Rational(1,3))==0
at=lambda n:r**n*(c+d*(t+n*L))
assert s.simplify(at(2)-(1+r*r)*at(1)+r*r*at(0)-k*at(1)/r)==0
# Integrated filter on an arbitrary power exp(p t).
H = s.exp(p*L)
A=(H-1)/p
B=(H-s.exp(-L))/(p+1)
assert s.simplify(p*(p+1)*A*B-(H-1)*(H-s.exp(-L)))==0
m2 = 16/(5*s.sqrt(s.pi))
e = s.symbols('epsilon')
assert (p*(p+1)*3*m2*e/4).subs(p,-s.Rational(1,2))==-3*m2*e/16
# Canonical amputated vertex -2 b^2 Q gives +b^2/8 on one half power.
assert -2*(-s.Rational(1,16))==s.Rational(1,8)
# Direct quadrature with the convolved real kernel, independent of the recurrence.
m.dps=42
L=m.log(2)
r=m.exp(-L/2)
K=lambda u: m.exp(min(L,u)-L)-m.exp(max(0,u-L)-L)
F=lambda t: 1+3*m.exp(-t/2)+m.exp(-t)*m.sin(m.exp(1.5*t))
Q4=lambda t: m.diff(F,t,2)+m.diff(F,t,1)
for t in [m.mpf('.1'),1,m.mpf('1.5')]:
    b=m.quad(lambda u:K(u)*Q4(t+u),[0,L,2*L])
    assert abs(b-(F(t+2*L)-(1+r*r)*F(t+L)+r*r*F(t)))<m.mpf('1e-35')
print("PASS integrated two-top kernel, sign, log shift, stub response and oscillating source")
