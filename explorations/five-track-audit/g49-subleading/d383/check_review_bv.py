import sympy as s
x,y,b,A,h,r0,r,z=s.symbols('x y b A h r0 r z', positive=True)
n=s.symbols('n', integer=True, nonnegative=True)
U=lambda f:y*s.diff(f,x)+s.I*y*s.diff(f,y)
V=lambda f:y*s.diff(f,x)-s.I*y*s.diff(f,y)
f=s.exp(s.I*x)/y
assert s.simplify(U(V(f))-V(U(f))-s.I*(U(f)+V(f)))==0
H=1+b/s.sqrt(y);Q=s.exp(2*s.pi*s.I*x-2*s.pi*y)
lap=lambda f:y**2*(s.diff(f,x,2)+s.diff(f,y,2))
assert s.simplify(lap(H*Q)/Q-b*(2*s.pi*s.sqrt(y)+3/(4*s.sqrt(y))))==0
J=s.Matrix([z*s.sqrt(A)/r,r/s.sqrt(A)]).jacobian([z,r]).det()
assert J==1/r
density=s.simplify(((z*s.sqrt(A)/r)**2*(r/s.sqrt(A))**(2*n+5))*J)
assert s.simplify(density-z**2*r**(2*n+2)*A**(-n-s.Rational(3,2)))==0
assert s.simplify(s.gamma(s.Rational(7,2))/s.gamma(3))==15*s.sqrt(s.pi)/16
P=1-s.exp(-x)*sum(x**j/s.factorial(j) for j in range(4))
assert s.simplify(x*s.diff(P,x)-x**4*s.exp(-x)/6)==0
assert s.simplify((4*s.pi*b*x*s.diff(P,x)).subs(x,1)-2*s.pi*b/(3*s.E))==0
print('Independent BV central connection, measure and background seam checks pass.')
