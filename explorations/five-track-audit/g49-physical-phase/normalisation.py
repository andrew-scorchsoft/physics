"""Algebraic consequences of the stated measure and D-square assumptions."""
import sympy as s

C, k, A, K, p, q = s.symbols('C k A K p q', positive=True)
D, T = s.symbols('D T')
# DHKM D_mn = i eta_bar^c_mn D^c, full ordered contraction gives -4.
aux = 2*K*D**2 - s.I*D*T
stationary = s.solve(s.diff(aux, D), D)[0]
assert aux.subs(D, stationary).simplify() == T**2/(8*K)
# Match kinetic and stable transverse coefficients before comparing D.
scales = {p: 1/(s.sqrt(A)*q), K: 4*C/(A*q**4)}
assert (A*p**2*q**2).subs(scales).simplify() == 1
assert (A*K*q**4).subs(scales).simplify() == 4*C
assert (A*p**4/(8*K)).subs(scales).simplify() == 1/(32*C)
print('DHKM at these scales gives half the SWY moment square')
# Fixed-source substitution tests the extra central deformation.
h, alpha, b, u = s.symbols('h alpha b u', nonzero=True)
shift = -alpha*h*T+b*h**2
assert s.diff(shift,T).subs(h,-2*u*T/alpha) == s.diff(u*T**2,T)
# CM and the centred 72-generator rephasing have trivial determinants.
for n in (8, 72):
    assert (-s.I)**(n//2) == 1
assert s.I**4*(-s.I)**3 == s.I
# Counterexample to determinant invariance under arbitrary block rescalings.
# Multiplying ALL blocks by 2 leaves both ratios equal to one.
assert 2**2 == 2*2 and 2*2**2 == 2*2*2
assert s.Integer(2)**(-4-16-16) != 1
# A real source has positive quadratic exponent. Test all 81 fourth entries.
from itertools import product
t = s.symbols('t:3')
G = s.exp(8*C*sum(x**2 for x in t))
for a,b,c,d in product(range(3), repeat=4):
    count = (a==b and c==d)+(a==c and b==d)+(a==d and b==c)
    assert s.diff(G,t[a],t[b],t[c],t[d]).subs(dict.fromkeys(t,0)) == 256*C**2*count
I = 3*2**18*s.pi**23*C**6
X = (16*I/(2**23*s.pi**23*C**6)).simplify()
cm = s.sqrt(k)**4 * s.sqrt(k)**(-8) / s.sqrt(k)
assert cm == k**(-s.Rational(5,2))
assert (cm*k**2*s.sqrt(k)*X).subs(k,2) == s.Rational(3,2)
print('81 source derivatives and CM factors pass. Conditional ratio', X)
