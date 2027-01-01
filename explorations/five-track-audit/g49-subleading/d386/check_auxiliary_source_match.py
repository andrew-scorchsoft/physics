"""D386 independent kinetic, endpoint and relative phase chart checks."""
import sympy as s
import mpmath as m

CA, gc, R, J = s.symbols("CA gc R J", nonzero=True)
N=gc**2*CA
CS=CA/4
PA=1/(2*CA)
PS=-2/CS
v=2*s.I*gc*CA
u=-v
assert s.simplify(v*v*PA+2*N)==0
assert s.simplify(v*u*PA-2*N)==0
assert s.simplify((v/(4*s.I))*(u/(4*s.I))*PS-2*N)==0
assert s.simplify(-(R/4+J)**2/CS+((R/4)**2+J**2)/CS+R*J/(2*CS))==0
# D346 Jw sign convention
assert s.simplify(-(-R/4+J)**2/CS+((-R/4)**2+J**2)/CS-R*J/(2*CS))==0

x,z=s.symbols("x z", positive=True)
r=(1-x)/(1+x)
integrandJ=z*r**z/(x*(1-x)/(1+x))
integrandI=z*r**z*(1+x*x)/(x*(1-x*x))
assert s.simplify(s.expand_power_base(integrandJ-integrandI+s.diff(r**z,x),force=True))==0

m.mp.dps=50
for z0 in [m.mpf("0.3"),m.mpf("-0.2"),m.mpf("0.000001")]:
    lo=m.mpf("0.03"); hi=m.mpf("0.97")
    r0=lambda x:(1-x)/(1+x)
    J0=lambda x:z0*r0(x)**(z0-1)/x
    I0=lambda x:z0*r0(x)**z0*(1+x*x)/(x*(1-x*x))
    assert abs(m.quad(lambda x:J0(x)-I0(x),[lo,hi])-(r0(lo)**z0-r0(hi)**z0))<m.mpf("1e-45")

G0=x/(1+x)**2
assert 2*(G0.subs(x,1)-G0.subs(x,0))==s.Rational(1,2)
assert -2-s.Rational(1,2)==-s.Rational(5,2)
q,a,b,th=s.symbols("q a b th", real=True, nonzero=True)
rot_a=q*a*s.exp(s.I*th)
const_a=q*a
assert s.simplify(s.diff(rot_a,th)/rot_a)==s.I
assert s.diff(const_a,th)==0
assert s.integrate(-1/(2*s.pi),(th,0,s.pi))==-s.Rational(1,2)
assert s.simplify((b*s.exp(2*s.I*th))/(a*s.exp(s.I*th))**2-b/a**2)==0
print("D386 auxiliary Gaussian normalization, common finite-cut identity, and relative phase shift checks passed.")
