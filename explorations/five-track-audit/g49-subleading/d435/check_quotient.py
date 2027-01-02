"""Exact fixed-point and CDF arithmetic for the specified quotient representative."""
import sympy as s
A,B,M=s.symbols('A B M', real=True, nonzero=True)
c=(A-M)*(B-M)/(A*B)
R1=(2*A-M)*(B-A-M)/(2*A*(B-A))
R2=(2*B-M)*(A-B-M)/(2*B*(A-B))
assert s.factor(R1+R2-s.Rational(3,2)-c/2)==0
p,q,u=s.symbols('p q u', positive=True)
G=1-(q*s.exp(-p*u)-p*s.exp(-q*u))/(q-p)
assert s.simplify(G.subs(u,0))==0
assert s.simplify(s.diff(G,u)-p*q*(s.exp(-p*u)-s.exp(-q*u))/(q-p))==0
assert s.simplify(s.limit(G,q,p)-(1-s.exp(-p*u)*(1+p*u)))==0
assert s.simplify(G.subs({p:q,q:p},simultaneous=True)-G)==0
x=s.symbols('x', nonnegative=True)
conv=s.integrate(p*s.exp(-p*x)*(1-s.exp(-q*(u-x))), (x,0,u),conds='none')
assert s.simplify(conv-G)==0
print('PASS fixed-point sum, radial CDF, derivative, coincident rates, symmetry, convolution')
