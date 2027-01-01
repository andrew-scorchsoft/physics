"""Exact and numerical diagnostics for D391 ordinary asymptotic flux; not a string proof."""
import sympy as s
import math
from scipy.integrate import quad
H,g,A,R,rho=s.symbols('H g A R rho',positive=True)
# Einstein D3 normal kinetic density.
det=(H**(-s.Rational(1,2)))**4*(H**s.Rational(1,2))**6
assert s.simplify(s.sqrt(det)*H**(-s.Rational(1,2)))==1
U=g+A/R**8
ax=-1/U
assert s.simplify(U**2*s.diff(ax,R)-s.diff(U,R))==0
res=(U**2-g**2)*s.diff(ax,R)
assert s.limit(R**17*res,R,s.oo)==-16*A**2/g
# Smeared six-dimensional BPS background.
U6=g+A/R**4
res6=(U6**2-g**2)*s.diff(-1/U6,R)
assert s.limit(R**9*res6,R,s.oo)==-8*A**2/g
# Four tangent integrals with d⁴rho =2π² rho³ drho.
assert s.integrate(2*s.pi**2*rho**3/(R**2+rho**2)**9,(rho,0,s.oo))==s.pi**2/(56*R**14)
assert s.integrate(2*s.pi**2*rho**3/(R**2+rho**2)**5,(rho,0,s.oo))==s.pi**2/(12*R**6)
# Normal Green function and exact known shortened cylinder split.
b=s.symbols("b",positive=True)
z=b*R**2
G=1/(4*s.pi**3*R**4)
short=G*(1+z)*s.exp(-z)
flux=lambda f:s.simplify(s.pi**3*R**5*s.diff(f,R))
assert flux(G)==-1
assert s.simplify(flux(short)+(1+z+z*z/2)*s.exp(-z))==0
assert s.simplify(flux(short)+flux(G-short))==-1
# Verify full massless heat integral, normal derivative, and finite cut independently.
s0=s.symbols('t',positive=True)
integrand=(4*s.pi*s0)**-3*s.exp(-R**2/(4*s0))
assert s.simplify(s.integrate(integrand,(s0,0,s.oo))-G)==0
T=s.symbols('T',positive=True)
assert s.simplify(s.integrate(integrand,(s0,0,T))-short.subs(b,1/(4*T)))==0
# Conservative exponent budget for six-dimensional split convolution, including region 4.
for m in (2,3,4):
    s0=4*(m-1)
    for d,e in ((4,4),(4,5),(5,4)):
        # When s0>6 the integral at first site is bounded; otherwise grows r^(6−s0).
        conv=min(e,e+s0-6)
        assert s0+e>6 and d+conv>5
        if m==2:assert d+conv==6+(d==5)+(e==5)
        else:assert d+conv==d+e
# Direct radial quadrature of the exact six-dimensional angular convolution benchmark
# f_s=(1+|x|²)^(-s/2), f_e similarly. Angular integration on S⁵ from S⁴ fibers.
def radial_conv(r,a,b):
    # Integrate angle via t=cos(theta), dΩ5=Ω4(1−t²)^(3/2)dt.
    Om4=8*math.pi**2/3
    def f(t):
        def polar(v):
            return (1-v*v)**1.5*(1+t*t+r*r-2*t*r*v)**(-b/2)
        ang=quad(polar,-1,1,epsabs=1e-12,epsrel=1e-7)[0]
        return Om4*t**5*(1+t*t)**(-a/2)*ang
    return quad(f,0,r/2,epsabs=1e-10)[0]+quad(f,r/2,2*r,epsabs=1e-10)[0]+quad(f,2*r,math.inf,epsabs=1e-10)[0]
for m in (2,3):
    a=4*(m-1)
    # Confirm predicted large-R current |J| times r^5 decreases.
    vals=[r**5 * (1+r*r)**-2 * radial_conv(r,a,4) for r in (10.,20.,40.)]
    assert vals[-1]<vals[1]<vals[0],(m,vals)
    print("m, scaled sphere-flux benchmark",m,vals)
print("D3 determinant, BPS charge residue, actual closed heat flux split and tube-convolution estimates passed.")
