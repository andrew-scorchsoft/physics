"""D376 leading wrapped KK bubble and exact partial-winding two-loop integral."""
import sympy as s
import mpmath as m
x=s.symbols('x', positive=True)
assert s.integrate(x*(1-x),(x,0,1))==s.Rational(1,6)
assert s.simplify(2*s.integrate(x/(1+x),(x,0,1))/3-2*(1-s.log(2))/3)==0
assert s.simplify(2*s.integrate(x*(1-x)*s.log(x),(x,s.Rational(1,2),1))+s.Rational(13,72)-s.log(2)/6)==0
# Derivative of exact inner integral kernel before z-integration
z=s.symbols('z', positive=True)
gam2=1-(1+z)*s.exp(-z); gam3=2-(z*z+2*z+2)*s.exp(-z)
assert s.simplify(gam2-gam3/z-(1+s.exp(-z)-2*(1-s.exp(-z))/z))==0
# Zero full winding from u integral & inner c,d cutoff variables
g,u=s.symbols('g u',positive=True)
assert s.integrate(u/(u+g)**4,(u,0,s.oo))==1/(6*g**2)
# independent direct positive partial-orbit integral in g/shape coords
m.mp.dps=45
b=m.mpf('1.3')
for eps in map(m.mpf,('0.3','0.08','0.01')):
 def kernel(z):
    return 1+m.exp(-z)+2*m.expm1(-z)/z if z else m.mpf(0)
 def exact(z):
    return z+1-m.exp(-z)-2*(m.euler+m.log(z)+m.e1(z))
 def A(x):return b**-3*x*(1-x)*exact(b/(eps*x))
 val=2*m.quad(A,[m.mpf('.5'),1])
 direct=2*b**-3*m.quad(lambda x:x*(1-x)*m.quad(kernel,[0,1,b/(eps*x)]),[m.mpf('.5'),1])
 assert abs(val-direct)<m.mpf('1e-39')*max(1,abs(val))
 asym=1/(4*eps*b*b)+b**-3*(-m.log(b/eps)/3-m.mpf(7)/36+(m.log(2)-m.euler)/3)
 print(eps,'exact',m.nstr(val,18),'finite expansion difference',m.nstr(val-asym,10))
 if eps<.02: assert abs(val-asym)<m.mpf('1e-39')
# Meromorphic Eisenstein neutral coefficient at s=1 after pole subtraction.
m.mp.dps=80
y=m.mpf('2.4')
e=m.mpf('1e-18')
def neutral(s):return 2*m.zeta(2*s)*y**s+2*m.sqrt(m.pi)*m.gamma(s-m.mpf('.5'))/m.gamma(s)*m.zeta(2*s-1)*y**(1-s)
fp=m.pi**2*y/3-m.pi*m.log(y)+2*m.pi*(m.euler-m.log(2))
assert abs(neutral(1+e)-m.pi/e-fp)<m.mpf('1e-15')
print('one-loop neutral E1 finite part and partial winding exact integral pass')
