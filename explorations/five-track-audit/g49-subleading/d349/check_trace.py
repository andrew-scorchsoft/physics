"""D349. Euclidean trace constants and finite transverse exchange."""
import sympy as s
import mpmath as mp
r,z,u,v=s.symbols("r z u v",positive=True)
for d in [4,6,10]:
    area=lambda n:2*s.pi**(s.Rational(n,2))/s.gamma(s.Rational(n,2))
    val=area(d)*s.integrate(s.exp(-2*u*r*r)*r**(d-3),(r,0,s.oo))
    assert s.simplify(val-s.pi**(d//2)*(2*u)**(1-d//2)/(d//2-1))==0
    cs=area(2*d)*s.integrate(r**(2*d-1)/(1+r*r)**(d+1),(r,0,s.oo))
    assert s.simplify(cs-s.pi**d/s.factorial(d))==0
def F(u):
    return ((u**-2-z/u)*s.exp(-u*z)+z*z*s.expint(1,u*z))/2
assert s.simplify(s.diff(F(u),u)+s.exp(-u*z)/u**3)==0
series=s.series(F(u),z,0,3).removeO().expand()
assert s.simplify(series.coeff(z,2)-(s.Rational(3,4)-(s.EulerGamma+s.log(u*z))/2))==0
assert s.simplify(series.coeff(z,2)-series.coeff(z,2).subs(u,v)-s.log(v/u)/2)==0
assert s.simplify(s.diff(series.subs(z,r*r),r,4).expand().coeff(s.log(r))+24)==0
mp.mp.dps=50
for U in (1,4):
    for Z in [mp.mpf('1e-4'),mp.mpf('0.7')]:
        direct=mp.quad(lambda t:mp.exp(-t*Z)/t**3,[U,mp.inf])
        assert abs(2*direct-((U**-2-Z/U)*mp.exp(-U*Z)+Z**2*mp.e1(U*Z)))<1e-42
print("Euclidean first trace, Cauchy bound and transverse log / finite stub difference pass")
