"""Referee 4. The hand identities in referee-4.md, for GENERAL functions (no powers).   Run: python referee-4-identities.py   (seconds). Every line must print 0."""
import sympy as sp
x,y,R,n,k2,V,L,lam=sp.symbols('x y R n k2 V Lam lam',positive=True); p=sp.Function('phi')(x); Z=sp.simplify; D=lambda f:sp.diff(f,x)
# step 5, pointwise: (R^2-x^2)(phi'+phi/x)^2 = (R^2-x^2)phi'^2 + 2R^2 phi^2/x^2 + total derivative
print('step 5, pointwise    :',Z(sp.expand((R**2-x**2)*(D(p)+p/x)**2-(R**2-x**2)*D(p)**2-2*R**2*p**2/x**2-D((R**2-x**2)*p**2/x))))
# kernel: 2R^2 (R-x)x - 6 x int_x^R y(y-x)dy = x^2(R^2-x^2)
print('step 5, kernel       :',Z(sp.expand(2*R**2*(R-x)*x-6*x*sp.integrate(sp.expand(y*(y-x)),(y,x,R))-x**2*(R**2-x**2))))
# D = n+2 kernel and pointwise identity, phi = x^(n/2) s
I=lambda j:(R**(j+2)-x**(j+2))/(j+2)-x*(R**(j+1)-x**(j+1))/(j+1)
print('D = n+2, kernel      :',Z(sp.expand(sp.powsimp(sp.expand((R**2*n*(n-1)*(n-2)/2*I(n-3)+n*R**n*(R-x)-n**2*(n+1)/2*I(n-1))-n/2*x**(n-1)*(R**2-x**2)),force=True))))
s=x**(-n/2)*p
lhs=(R**2-x**2)*x**n*D(s)**2+R**2*k2*x**(n-2)*s**2; rhs=(R**2-x**2)*D(p)**2+R**2*(k2+n*(n-2)/4)*p**2/x**2
print('D = n+2, pointwise   :',Z(sp.expand(sp.simplify(lhs-rhs+n*(n+2)/4*p**2+D(n/2*(R**2-x**2)*p**2/x)))))
# edge Hessian: displacement V along k on the upper cone, response of a th_k + c int a du (first order in V; D^2 V = -lam V)
f=lambda r:1-L*r**2/3; F=f(R); r=R-F*V/2; c=3/R**2-L; e=sp.symbols('e')
th=2/r*f(r)/F-lam*V/R**2; resp=sp.diff((-F*r+c*sp.Rational(2,3)*r**2/th).subs(V,e*V),e).subs(e,0)
print('Hessian(k,k)-f mu V/2:',Z(resp-F*(lam-2)*V/2))
U=sp.symbols('U'); resp=sp.diff((-(R+U)*f(R+U)-lam*U+c*(R+U)**3/3).subs(U,e*U),e).subs(e,0)
print('Hessian(k,l)+mu U    :',Z(resp+(lam-2)*U))
# slide of K: -(R/f)K + (R^2/f) dK integrand
print('slide of K           :',Z(-R*(x-x**2/R)-R**2*(1-x/R)**2/2+(R**2-x**2)/2))
