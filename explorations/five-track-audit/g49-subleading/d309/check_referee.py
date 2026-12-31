"""Independent symbolic and exact angular/radial check of six-monomial response."""
import sympy as s
n = s.symbols('n', integer=True, nonnegative=True)
A,B,C,D,E,F = coeffs = s.symbols('A B C D E F')
L = A+(n+2)*B+2*n*C+2*n*D/(n+1)+2*n*(2*n+1)*E/(n+1)+F/(n+1)
P0=A+2*B+F
P1=A+3*B+2*C+2*D+2*E
P2=B+2*C+4*E
assert s.simplify((n+1)*L-(P0+n*P1+n*n*P2)) == 0
M = s.Matrix([[s.diff(P,v) for v in coeffs] for P in (P0,P1,P2)])
null_vectors = [s.Matrix(v) for v in [(4,-2,1,0,0,0),(0,0,-2,1,1,0),(-2,0,0,1,0,2)]]
assert M.rank() == 3
assert s.Matrix.hstack(*null_vectors).rank() == 3
for v in null_vectors:
    assert M*v == s.zeros(3,1)
r,u,j=s.symbols('r u j', positive=True)
terms=[r,r**3,r*(j*r*u),j*u,r*j**2,1/r]
for k in range(5):
    poly = sum((j*r*u)**m/s.factorial(m) for m in range(2*k+1))
    def integ(expr):
        # angular integration analytic; only even u powers survive.
        p = s.Poly(s.expand(expr*poly).coeff(j,2*k),u)
        angular = sum(2*c/(m+1) for (m,),c in p.terms() if m%2==0)
        return s.integrate(r**2*angular*s.exp(-r*r),(r,0,s.oo))
    res = s.simplify(sum(c*integ(t) for c,t in zip(coeffs,terms))/integ(1))
    relative = s.gamma(k+2)/s.gamma(k+s.Rational(3,2))
    assert s.simplify(res-relative*L.subs(n,k))==0
    if k==2:
        assert s.simplify(res-16/(5*s.sqrt(s.pi))*(A+4*B+4*C+4*D/3+20*E/3+F/3))==0
print('Quotient rank three; three independent null directions; n=0..4 direct integrals passed.')
