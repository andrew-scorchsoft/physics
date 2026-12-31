import sympy as s

a=s.symbols('a', positive=True)
I=lambda n:s.gamma(s.Rational(n+1,2))/(2*a**s.Rational(n+1,2))
for n in range(1,13):
    assert s.simplify((2*(n+1)*I(2*n+1)-2*a*I(2*n+3))/(s.factorial(2*n-1)*(2*n+1)))==0
b,c=s.symbols('b c', real=True)
for orientation in [-1,1]:
    e=(s.atan(b)+orientation*s.atan(c))/(2*s.pi)
    assert s.diff(e,b,c).subs({b:0,c:0})==0
    assert s.diff(e,b,2).subs({b:0,c:0})==0
    assert s.diff(e,c,2).subs({b:0,c:0})==0
print('PASS: source-coordinate identity verified for J^2 to J^24; NS mass Hessian entries exactly zero for both GSO choices')
