"""Saturated pole extraction by angular coefficients and a radial check."""
import sympy as s
P,B,C,Q,x,y=s.symbols('P B C Q x y')
j=s.Symbol('j')
# x=|v| is formal. Degree 4 in v is degree 8 in lambda.
def angular4(poly):
    return s.integrate(poly.expand().coeff(x,4),(y,-1,1))/2
def calibrated(n):
    norm=angular4((j*j+2*j*x*y+x*x)**(n+2)).expand().coeff(j,2*n)
    shift=angular4(-2*(n+2)*(P*j*j+B*j*x*y+C*x*x)*
                   (j*j+2*j*x*y+x*x)**(n+1)).expand().coeff(j,2*n)
    return s.cancel(Q+shift/norm)
def formula(n):
    return Q-2*(n*(2*n+1)*P+4*n*B+10*C)/(2*n+5)
for n in range(10):
    assert s.simplify(calibrated(n)-formula(n))==0
w=[5,-7,3]
obs=[calibrated(i) for i in range(3)]
L=3*Q-2*P+8*B-20*C
assert s.expand(3*sum(a*b for a,b in zip(w,obs))-L)==0
assert s.expand(10*obs[0]-7*obs[1]-L).subs(P,0)==0
mat=s.Matrix(obs).jacobian([P,B,C,Q])
assert mat.rank()==3 and mat*s.Matrix([0,1,1,4])==s.zeros(3,1)
print("saturated density",obs, "kernel",list(mat.nullspace()[0]))

# Direct radial insertion after lambda saturation.
a,b,c,d,e,f=s.symbols('A B0 C0 D E F')
def scaled(n):
    def radial(power):
        return s.gamma(n+s.Rational(3+power,2))/s.gamma(n+2)
    return (a+2*n*c)*radial(1)+b*radial(3)+(2*n*d+2*n*(2*n+1)*e+f)*radial(-1)
assert s.expand(3*(scaled(2)-2*scaled(1)+scaled(0)))==f-2*d+2*e
# Representatives T², {T,S}/2, S² in upper Schur block.
sub={d:-4*B,e:-P,f:3*Q-20*C}
assert s.expand(3*(scaled(2)-2*scaled(1)+scaled(0)).subs(sub)-L)==0
assert s.expand(10*obs[0]-7*obs[1]-L)==8*P
assert s.simplify(s.gamma(s.S(4))/s.gamma(s.Rational(7,2))-16/(5*s.sqrt(s.pi)))==0
print("m2=16/(5 sqrt(pi)); two-point error in L with P1 unfixed:",8*P)
assert [s.simplify(scaled(n).subs({a:0,b:0,c:s.S.Half,d:-1,e:0,f:0})) for n in range(3)]==[0,0,s.Rational(2,3)]
print("two protected projections alone permit 2/3 in m2 units")
