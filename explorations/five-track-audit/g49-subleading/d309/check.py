import sympy as s
n=s.symbols('n', integer=True, nonnegative=True)
A,B,C,D,E,F=s.symbols('A B C D E F')
L=A+(n+2)*B+2*n*C+2*n/(n+1)*D+2*n*(2*n+1)/(n+1)*E+F/(n+1)
assert s.simplify(L.subs(dict(zip([A,B,C,D,E,F],[4,-2,1,0,0,0]))))==0
assert s.simplify(L.subs(dict(zip([A,B,C,D,E,F],[0,0,-2,1,1,0]))))==0
assert s.simplify(L.subs(dict(zip([A,B,C,D,E,F],[-2,0,0,1,0,2]))))==0
P=s.Poly(s.cancel((n+1)*L),n)
print('Moment numerator:',P.as_expr())
M=s.Matrix([[s.diff(L.subs(n,j),v) for v in [A,B,C,D,E,F]] for j in range(3)])
assert M.rank()==3
print('All-moment nullspace:',M.nullspace())
assert s.simplify(L.subs(n,2))==A+4*B+4*C+s.Rational(4,3)*D+s.Rational(20,3)*E+F/3
r=s.symbols('r', positive=True)
J=s.symbols('J', real=True)
# Independent direct moment integration using angular variable u = cos(theta).
u=s.symbols('u', real=True)
for j in range(5):
    terms=[r,r**3,r*(J*r*u),J*u,r*J**2,1/r]
    expo=sum((J*r*u)**k/s.factorial(k) for k in range(2*j+1))
    def integ(p):
        t=s.expand(p).coeff(J,2*j)
        return s.integrate(s.integrate(t,(u,-1,1))*r**2*s.exp(-r*r),(r,0,s.oo))
    base=integ(expo)
    radial=integ(r*expo)/base
    result=s.simplify(sum(v*integ(t*expo)/base for v,t in zip([A,B,C,D,E,F],terms))/radial)
    assert s.simplify(result-L.subs(n,j))==0
print('Independent radial/angular integrals at n=0..4 passed.')

# BPS cubic relation and coordinate changes in unscaled variables
x,b,c=s.symbols('x b c',real=True)
defect=1+s.sqrt((1+b*b*x*x)*(1+c*c*x*x))-s.sqrt((2-b*c*x*x)**2+(b+c)**2*x*x)
assert s.expand(s.series(defect,x,0,4).removeO()-x*x*(b+c)**2/4)==0
a,t,d,j,K=s.symbols('a t d j K',nonzero=True)
V=a*r*r-x*r+d*a*t*r**3-j*t*x*r**2+K*x*x*r
assert s.simplify(V.subs(r,x/(2*a))+x*x/(4*a)-x**3*(d*t-2*j*t+4*a*K)/(8*a*a))==0
print('BPS defect and saddle expansion passed.')
