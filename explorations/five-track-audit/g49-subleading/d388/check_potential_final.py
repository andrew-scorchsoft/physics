"""D388 final: verify constant translation algebra and directional bridge."""
import sympy as s
# A finite model of the kinetic algebra with symmetric bilinear and commuting G.
# Q is symmetric in this representative; its null vector makes shift terms zero.
Q=s.diag(2,3,0); G=s.diag(5,7,11)
t=s.Matrix(s.symbols('t0:3')); psi=s.Matrix(s.symbols('p0:3'))
eta=s.Matrix([0,0,s.Symbol('e')]); J=s.Matrix(s.symbols('j0:3'))
S=lambda v: (-v.T*Q*G*v/2+v.T*Q*psi+J.T*v)[0]
assert Q*eta==s.zeros(3,1) and Q*G==G*Q
assert s.expand(S(t+eta)-S(t)-(J.T*eta)[0])==0
# Actual stripped bridge quotient of D386 + D348.
a,b,r=s.symbols('a b r',real=True)
expr=a*a*r*r/((a*a+b*b)*r*r)
assert s.cancel(expr)==a*a/(a*a+b*b)
assert expr.subs({a:1,b:0})==1 and expr.subs({a:0,b:1})==0
assert expr.subs({a:3,b:4})==s.Rational(9,25)
print('PASS: microscopic shift algebra and distinct finite directional bridge limits')
