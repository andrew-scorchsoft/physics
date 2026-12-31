from fractions import Fraction
import sympy as s
x,b,r,t=s.symbols('x b r t')
det_inverse=(1+b*x)**(-8)
assert s.diff(det_inverse,x).subs(x,0)==-8*b
Cd=s.pi**3/t
assert s.simplify((-r/4)*(-2/Cd)-r*t/(2*s.pi**3))==0
assert -8*Fraction(64,5)==Fraction(-512,5)
u=s.symbols('u', real=True)
assert s.simplify((-s.pi*u)/(-s.I*u)+s.I*s.pi)==0
assert s.simplify(s.I/2*(-s.I*s.pi)-s.pi/2)==0
print("PASS: odd-coordinate inverse determinant, SWY auxiliary sewing factor, n=2 weighted shift, and diagnostic phase ratios")
