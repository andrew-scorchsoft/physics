"""Exact checks of radial spectator second-difference and a false-positive profile."""
import sympy as s
import mpmath as mp
x=s.symbols('x', positive=True)
K=x**3*s.exp(-x)
assert s.simplify(s.diff(K,x,2)/6-x*s.exp(-x)*(1-x+x*x/6))==0
assert s.simplify(-s.diff(x*x*s.exp(-x),x)/2-(x*x/2-x)*s.exp(-x))==0

def moments(q):
    return [s.simplify(s.integrate(x**(n+1)*s.exp(-x)*q,(x,0,s.oo))/s.factorial(n+1)) for n in range(3)]
def second(v):
    return s.simplify(v[2]-2*v[1]+v[0])

def rhs(q):
    return s.simplify(s.integrate(K*s.diff(q,x,2),(x,0,s.oo))/6)

b=s.symbols('b')
for q in [s.Integer(1),x,x**2,1/x, s.exp(-x)*(2*x*x-6*x+3), s.exp(-x),x**s.Rational(1,2)]:
    m=moments(q)
    assert s.simplify(second(m)-rhs(q))==0, (q,m)
    affine=second([(b+n)*a for n,a in enumerate(m)])
    byparts=(b+2)*rhs(q)+s.integrate(x*x*s.exp(-x)*s.diff(q,x),(x,0,s.oo))
    assert s.simplify(affine-byparts)==0,(q,affine,byparts)
assert moments(1/x)==[1,s.Rational(1,2),s.Rational(1,3)]
assert second(moments(1/x))==s.Rational(1,3)
assert moments(s.exp(-x)*(2*x*x-6*x+3))==[0,0,s.Rational(1,16)]
assert second([(b+n)*a for n,a in enumerate(moments(x))])==2
# Independent direct radial quadrature (normalisation computed separately).
mp.mp.dps=50
for f,q2 in [(lambda r: r/(1+r*r),lambda z:2/(1+z)**3), (lambda r:r*mp.exp(-r*r)*(2*r**4-6*r*r+3),lambda z:mp.exp(-z)*(2*z*z-14*z+19))]:
    a=[]
    for n in range(3):
        z=mp.quad(lambda r:r**(2*n+2)*mp.exp(-r*r)*f(r),[0,1,mp.inf])
        m=mp.quad(lambda r:r**(2*n+3)*mp.exp(-r*r),[0,1,mp.inf])
        a.append(z/m)
    direct=a[2]-2*a[1]+a[0]
    alt=mp.quad(lambda z:z**3*mp.exp(-z)*q2(z)/6,[0,1,mp.inf])
    assert abs(direct-alt)<mp.mpf('1e-45'), (direct,alt)
print('Exact Laguerre curvature, seven profile identities, spectator factors, smooth blind-region example and direct radial quadratures passed.')
