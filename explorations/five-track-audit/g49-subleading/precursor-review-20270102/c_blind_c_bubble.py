import sympy as sp
t,a,y,s=sp.symbols('t a y s',positive=True)
# scalar: int dy-param D^2 log D ; D=m2-x(1-x)s ; full: ∝ -log D
x=sp.symbols('x',positive=True); w=x*(1-x)
f=(a-w*s)**2*sp.log(a-w*s); g=sp.log(a-w*s)
co=lambda h,n: sp.integrate(sp.expand(sp.diff(h,s,n).subs(s,0)/sp.factorial(n)),(x,0,1))
L=sp.log(a)
sc=[sp.expand(co(f,n)) for n in range(5)]; fu=[sp.expand(co(g,n)) for n in range(3)]
print('scalar D^2 log D Taylor s^0..s^4',sc); print('full log D Taylor s^0..',fu)
# scalar normalised so that massless-limit log coefficient =1:
N=30
print('ratio log order',N*fu[0].coeff(L)/(30*sc[2].coeff(L))," next",sp.simplify(N*fu[1]/(30*sc[3])),'next-next',sp.simplify(N*fu[2]/(30*sc[4])))
z=sp.symbols('z',positive=True)
for j in (1,2): print('dispersive j',j, N*sp.integrate(z**(j-1)*sp.sqrt(1-z),(z,0,1))/sp.integrate(z**(j-1)*(1-z)**sp.Rational(5,2),(z,0,1)))
b=sp.symbols('b')
print('sector ratios at next order S,F,T:',[sp.simplify(sp.integrate((e.subs(b,sp.sqrt(1-z)))*sp.sqrt(1-z),(z,0,1))/sp.Rational(2,7)) for e in (5*b**4,20*b**2-8*b**4,30-20*b**2+3*b**4)])
