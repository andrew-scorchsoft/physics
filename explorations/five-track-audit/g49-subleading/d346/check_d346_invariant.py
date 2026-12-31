import sympy as s
A,B,C,D,E,F,n=s.symbols('A B C D E F n')
U=A+2*B+2*D-2*E;p=B+2*C+4*E;L=F-2*D+2*E
y=A+(n+2)*B+2*n*C+(2*n*D+2*n*(2*n+1)*E+F)/(n+1)
assert s.cancel(y-U-p*n-L/(n+1))==0
for k in range(6):
    I=lambda j:s.gamma(s.Rational(j+1,2))/2
    assert s.simplify(I(2*k+3)/I(2*k+2)-s.gamma(k+2)/s.gamma(k+s.Rational(3,2)))==0
    assert s.simplify(I(2*k+5)/I(2*k+3)-(k+2))==0
    assert s.simplify(I(2*k+1)/I(2*k+3)-1/s.Integer(k+1))==0
u,pp,ll,e0,e1,e2,b,c=s.symbols('u p L e0 e1 e2 b c')
Y=lambda i:u+pp*i+ll/s.Integer(i+1)
sol=s.solve([Y(0)+e0,Y(1)+e1],[u,ll]);assert s.simplify(sol[ll]-2*(pp+e1-e0))==0
H=s.expand((Y(2)+e2).subs(sol));assert s.simplify(H-(2*pp+3*e2-4*e1+e0)/3)==0
assert s.simplify(H.subs({e0:8*b-6*c,e1:8*b-7*c,e2:8*b-8*c})-2*(pp-c)/3)==0
# Coordinate IBP directions, stationarity with analytic field shift and cubic source change.
for v in [(4,-2,1,0,0,0),(0,0,-2,1,1,0),(-2,0,0,1,0,2)]:
    assert p.subs(dict(zip((A,B,C,D,E,F),v)))==0
x,j,eps,alpha,beta=s.symbols('x j eps alpha beta',positive=True)
base=-x*x+j*x
var=(base.subs(x,x+eps*(alpha*x**2+beta*x*j))-base).expand().coeff(eps)
assert var.subs(x,j/2)==0
assert s.expand((j+alpha*j**3)**2).coeff(j,3)==0
assert s.expand((j+alpha*j**2)**2).coeff(j,3)==2*alpha
assert s.simplify((B*x**3+C*x*j*x+E*x*j*j).subs(x,j/2)-p*j**3/8)==0
# Direct differentiation in g, degree increments. a allowed to be arbitrary.
g,a,a0,a1,weight=s.symbols('g a a0 a1 weight',positive=True)
pre=g**a*(a0+s.sqrt(g)*a1)
scaled=s.simplify((g*g*s.diff(pre,g)+weight*g*pre)/g**a)
assert s.simplify(scaled-g*((a+weight)*a0+(a+weight+s.Rational(1,2))*a1*s.sqrt(g)))==0
assert s.simplify(1/(16*s.pi**2)*s.gamma(6)/(2*s.pi)**6-15/(128*s.pi**8))==0
print('D346: polynomial, protected reduction, stationary and soft checks passed')
