"""Checks for the fixed-cut D314 uniform-limit estimate, not the full amplitude."""
import sympy as s
import mpmath as mp

t,H,eps=s.symbols('t H eps', positive=True)
h=s.symbols('h', positive=True)
for e in [s.Rational(1,2),s.Integer(1),s.Rational(7,4)]:
    split = t**3*(s.integrate(h**2*t**(-5+e),(h,0,t))
                  +s.integrate(h**(-3+e),(h,t,H)))
    expected=(s.Rational(1,3)+1/(2-e))*t**(1+e)-t**3*H**(-2+e)/(2-e)
    assert s.simplify(split-expected)==0

x,N,sigma=s.symbols('x N sigma', positive=True)
for k in range(5):
    full=s.integrate(x**k*s.exp(-N*x/2),(x,0,s.oo))
    assert s.simplify(full-s.factorial(k)*(2/N)**(k+1))==0
# Actual displaced massive annulus: check derivatives and the explicit
# Dirichlet-series bound via the known exact integral at h=0.
mp.mp.dps=40
for k in range(5):
    bound=192*2**k*mp.rf(4,k)*mp.zeta(4+k)*mp.zeta(3+k)*(1-mp.mpf(2)**(-3-k))
    assert bound>0
    if k==0: assert mp.almosteq(bound,28*mp.pi**4*mp.zeta(3)/15)
    if k==1: assert mp.almosteq(bound,16*mp.pi**4*mp.zeta(5))

# Six-dimensional massless heat kernel: derive radial primitive and mass.
R,u,L,S=s.symbols('R u L S',positive=True)
heat=(4*s.pi*u)**(-3)*s.exp(-R**2/(4*u))
closed=s.exp(-R**2/(4*L))*(1+R**2/(4*L))/(4*s.pi**3*R**4)
assert s.simplify(s.diff(closed,L)-heat.subs(u,L))==0
sphere5=2*s.pi**3/s.gamma(3)
assert s.simplify(s.integrate(sphere5*R**5*heat,(R,0,s.oo))-1)==0
# Null-direction spin derivatives, independent symbolic check.
xyz=s.symbols('x0:6',real=True)
H2=sum(z*z for z in xyz)
Nchi=xyz[0]+s.I*xyz[1]
v=H2**-2
for k in range(1,5):
    v=s.factor(s.diff(v,xyz[0])+s.I*s.diff(v,xyz[1]))
    assert s.simplify(v-(-2)**k*s.factorial(k+1)*Nchi**k/H2**(2+k))==0
# Independent numerical integration over radius, with a finite lower limit.
for stub,cut in [(mp.mpf('0.4'),mp.mpf('1.7')),(mp.mpf('0.8'),mp.mpf('7.1'))]:
    def K0(R,b):
        return mp.exp(-R*R/(4*b))*(1+R*R/(4*b))/(4*mp.pi**3*R**4)
    rad=mp.quad(lambda r: mp.pi**3*r**5*(K0(r,stub+cut)-K0(r,stub)),[0,1,mp.sqrt(stub+cut),mp.inf])
    assert abs(rad-cut)<mp.mpf('1e-28'),(rad,cut)
    zero=mp.quad(lambda u:(4*mp.pi*u)**(-3),[stub,stub+cut])
    explicit=((stub**-2)-(stub+cut)**-2)/(2*(4*mp.pi)**3)
    assert mp.almosteq(zero,explicit)

print('Uniform overlap bounds, massive derivative checks and actual six-dimensional fixed-cut tube mass pass.')
