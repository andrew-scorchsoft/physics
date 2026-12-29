"""Which D is marginal, if you change one ingredient at a time?  (exact, sympy)"""
import sympy as sp
D,R,rho,G=sp.symbols('D R rho G',positive=True)
Om=2*sp.pi**((D-1)/2)/sp.gamma((D-1)/2); n=D-2
A=Om*R**n; V=2*Om*R**D/(D*(D-1))
lam=sp.simplify(sp.diff(A,R)/sp.diff(V,R)); print('dA/dV =',lam,'; (D-1)(D-2)/2R^2 = de Sitter Lambda of radius R:',sp.simplify(lam-(D-1)*(D-2)/(2*R**2))==0)
wob=lam*sp.sqrt(V/rho); ever=8*sp.pi*G/sp.sqrt(V/rho)
print('exponent of wobble:',sp.simplify(R*sp.diff(sp.log(wob),R)),'; of Lambda_everpresent/H^2:',sp.simplify(R*sp.diff(sp.log(ever/lam),R)),'; wobble*(Lambda_ever/lam)/8piG =',sp.simplify(wob*ever/lam/(8*sp.pi*G)))
print('D=4 wobble =',sp.N((wob*sp.sqrt(rho)).subs(D,4)),'/sqrt(rho); /4 =',sp.N((wob*sp.sqrt(rho)/4).subs(D,4)))
c,a=sp.symbols('c alpha')
print('size R^(D-c), scatter V^alpha -> marginal D =',sp.solve(sp.Eq(-c+a*D,0),D),' (c=codimension; edge c=2)')
p=sp.symbols('p'); print('p-form: trace of T ~ D-2(p+1), zero at D =',sp.solve(D-2*(p+1),D))
