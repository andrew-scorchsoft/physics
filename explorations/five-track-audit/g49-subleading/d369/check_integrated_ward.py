"""D369 actual leading radial power/grading and auxiliary checks."""
import math
import sympy as S
import mpmath as mp
b,d,m,l,e,f,k=S.symbols('b d m l e f k')
weight=d-b-m/2+3*l/2+2*e+2*f+4*k
eta=4+2*e+2*f+4*k
# Qχ supplies one λ. W Yukawa power and χ μ mass power.
ex_chi=5+d+(l+1-m)/2-4-(b+7-l)
# Qw supplies one μ. χ Gaussian power integrated on |w|=U.
ex_w=3+b+8-l-6-d-(l-m-1)/2
assert S.simplify(ex_chi-(weight-S.Rational(3,2)-eta))==0
assert S.simplify(ex_w-(-weight+S.Rational(3,2)+eta))==0
# Absolute shell exponent for the corresponding leading top polynomial.
ex_top=6+d+(l-m)/2-4-(b+8-l)
assert S.simplify(ex_top-(weight-2-eta))==0
# Explicit admissible weight-3/2 primitive example with b+m >=2:
# k=0, b=2, d=2, l=1, m=0 (Qχ gives λ^2).
assert weight.subs({d:2,b:2,l:1,m:0,e:0,f:0,k:0})==S.Rational(3,2)
# Derivative-generated Gaussian auxiliary polynomial identities.
W,F,a=S.symbols('W F a', real=True)
for E in range(5):
    pol=S.exp(a*W**2)*(S.diff(S.exp(F*W-a*W**2),W,E)/S.exp(F*W))
    pol=S.simplify(pol)
    assert S.Poly(pol,W).degree()<=E
    if E==2: assert S.simplify(pol-((F-2*a*W)**2-2*a))==0
# Numeric large χ bound with actual quartic and real flux upper bound.
mp.mp.dps=33
a=mp.mpf('.19'); F=mp.mpf('.8')
# b=2,d=2,l=1,m=0 gives p=b+7-l=8, χ^3.
for L in [4,10,30]:
    # Rescale U=v/L for numerical conditioning.
    val=L**(-4)*mp.quad(lambda v:v**11*mp.exp(-v*v-a*v**4/L**4+F*v*v/L**2),[0,1,mp.inf])
    # Bound using the ordinary broadening e^{-v²/2} after absorbing F.
    assert abs(val)*L**4 < mp.quad(lambda v:v**11*mp.exp(-v*v/2),[0,1,mp.inf])
# Reciprocal small-w test with Qw: l=1,m=0 saturates, χ^2.
for U in [mp.mpf('.01'),mp.mpf('.05'),mp.mpf('.2')]:
    flux=U**4*mp.exp(-a*U**4+F*U**2)*mp.gamma(4)/2
    assert flux/U**4 < mp.gamma(4)
# Leading absolute holomorphic-radius moment for d<6, n=0,F=0.
den=mp.quad(lambda r:r*r*mp.exp(-a*r*r),[0,1,mp.inf])
for D in [0,1,2,4,mp.mpf('5.5')]:
    val=mp.gamma(1+D/2)*mp.quad(lambda r:r**(2-D/2)*mp.exp(-a*r*r),[0,1,mp.inf])/den
    target=mp.gamma(1+D/2)*a**(D/4)*mp.gamma((3-D/2)/2)/mp.gamma(mp.mpf('1.5'))
    assert abs(val-target)<mp.mpf('1e-7')
# d=6 gives real logarithmic divergence; difference per decade -> log10.
for cut in [mp.mpf('1e-3'),mp.mpf('1e-5')]:
    decade=mp.quad(lambda r:mp.exp(-a*r*r)/r,[cut/10,cut])
    assert abs(decade-mp.log(10))<mp.mpf('1e-6')
# Direct 1D Fourier moments with actual fixed bounded W and source F.
for E in [0,1,2,4]:
    AA=mp.mpf('.11'); FF=mp.mpf('.6'); WW=mp.mpf('1.3')
    direct=mp.quad(lambda s:(FF+1j*s)**E*mp.exp(-s*s/(4*AA)+(FF+1j*s)*WW)/mp.sqrt(4*mp.pi*AA),[-mp.inf,0,mp.inf])
    derived=mp.diff(lambda w:mp.exp(FF*w-AA*w*w),WW,E)
    assert abs(direct-derived)<mp.mpf('1e-27')
print("PASS: exact charge-one reciprocal boundary counts, auxiliary Fourier moments and radial moment threshold")
