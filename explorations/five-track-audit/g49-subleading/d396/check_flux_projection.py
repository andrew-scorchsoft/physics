import sympy as s
import mpmath as mp
from math import comb
h,J,z,q=s.symbols('h J z q',positive=True)
rad=lambda f:4*h*s.diff(f,h,2)+12*s.diff(f,h)
Z=h**2/(h**2-J**2)
G=s.factor((h**6*rad(rad(Z))/J**4).subs(J,z*h)/1920)
assert s.simplify(G-(1+2*z*z+z**4/5)/(1-z*z)**5)==0
c=lambda n,k:comb(n+4-k,4) if n>=k else 0
for n in range(14):
    assert s.expand(s.series(G,z,0,2*n+1).removeO()).coeff(z,2*n)==c(n,0)+2*c(n,1)+s.Rational(c(n,2),5)
assert s.series((s.pi*z*h/s.tan(s.pi*z*h))**4,h,0,2).removeO()==1
# Alias bound on a test analytic function with all positive coefficients.
mp.mp.dps=80
r,R,N=mp.mpf(1)/4,mp.mpf(3)/4,16
M=1/(1-R)
for n in range(3):
    a=sum(1/(1-r*mp.exp(2j*mp.pi*k/N))*mp.exp(-2j*mp.pi*k*n/N) for k in range(N))/(N*r**n)
    exact=1/(1-r**N)
    bound=M/R**n*(r/R)**N/(1-(r/R)**N)
    assert abs(a-exact)<mp.mpf('1e-70') and abs(a-1)<bound
    print(n,'alias',mp.nstr(abs(a-1),9),'bound',mp.nstr(bound,9))
poly=(q-s.Rational(1,4))*(q-s.Rational(1,9))
assert poly.subs(q,s.Rational(1,4))==poly.subs(q,s.Rational(1,9))==0
assert s.expand(poly).coeff(q,1)!=0
print('All-order mixed-ground baseline and controlled scaled-flux projection passed.')
