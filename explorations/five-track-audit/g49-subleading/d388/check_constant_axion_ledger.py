import sympy as s
x,y,k,hE,R=s.symbols('x y k hE R',positive=True)
Q=s.exp(2*s.pi*s.I*k*x-2*s.pi*k*y); f=s.Function('f')(y)
A=lambda z:y*s.diff(z,x); D=lambda z:y*s.diff(z,y)
U=lambda z:A(z)+s.I*D(z); V=lambda z:A(z)-s.I*D(z)
Delta=lambda z:y*y*(s.diff(z,x,2)+s.diff(z,y,2))
assert s.simplify(U(Q*f)-s.I*Q*D(f))==0
assert s.simplify(V(Q*f)-Q*(4*s.pi*s.I*k*y*f-s.I*D(f)))==0
assert s.simplify(U(V(Q*f))-s.I*V(Q*f)-Delta(Q*f))==0
assert s.simplify(Delta(Q*f)-Q*(D(D(f))-D(f)-4*s.pi*k*y*D(f)))==0
h=hE/s.sqrt(y)
assert s.simplify(Delta(h*R)-3*h*R/4)==0
assert s.simplify(Delta(s.exp(-h*R))/s.exp(-h*R)-((h*R)**2-3*h*R)/4)==0
J=s.symbols('J')
logZ=2*s.pi*s.I*k*x+s.Function('s')(y,J)
assert s.diff(logZ,x,y)==s.diff(logZ,x,J)==s.diff(logZ,x,2)==0
assert s.diff(logZ,x)==2*s.pi*s.I*k
L,G=s.symbols('L G',nonzero=True)
K=L*s.Matrix([[0,1],[1,-G]])
assert s.simplify(K.inv()-s.Matrix([[G,1],[1,0]])/L)==s.zeros(2)
t,pn,nn=s.symbols('t pn nn',nonzero=True)
assert s.limit(t*nn/(2*t*pn),t,0)==nn/(2*pn)
print('constant axion / Hessian / doubled-pair inverse checks passed')
