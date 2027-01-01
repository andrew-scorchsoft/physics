"""Independent long-range Page-current checks.  No physical string E proof."""
import sympy as S
import mpmath as mp

r,u,H0,c=S.symbols('r u H0 c',positive=True)
R2=r*r+u*u
H=H0+c/R2**4
# Green-Gutperle C0=chi+i/H0-i/H; their current j=e^(2phi)dC0/2.
dC=S.diff(-S.I/H,r)
j=S.simplify(H**2*dC/2)
jlin=H0**2*dC/2
assert S.simplify(j-S.I*S.diff(H,r)/2)==0
assert S.simplify((j-jlin)-j*(1-H0**2/H**2))==0
# integrate tangent 4 coordinates using ∫d^4u/(r²+u²)^ν.
I=lambda v:S.pi**2*S.gamma(v-2)/S.gamma(v)*r**(4-2*v)
assert S.simplify(I(5)-S.pi**2/(12*r**6))==0
assert S.simplify(I(9)-S.pi**2/(56*r**14))==0
point_linear_normal=-4*S.I*c*r*I(5)
point_nonlinear_leading=-8*S.I*c*c/H0*r*I(9)
assert S.simplify(point_linear_normal+S.I*c*S.pi**2/(3*r**5))==0
assert S.simplify(point_nonlinear_leading+S.I*c*c*S.pi**2/(7*H0*r**13))==0
Om5=S.pi**3
Om9=S.pi**5/12
assert S.simplify(point_linear_normal*Om5*r**5-(-4*S.I*c*Om9))==0

mp.mp.dps=60
for rad in (mp.mpf(2),mp.mpf(8),mp.mpf(16)):
    a=mp.quad(lambda t:2*mp.pi**2*t**3*(-4*rad/(rad*rad+t*t)**5),
              [0,rad,4*rad,mp.inf])
    b=mp.quad(lambda t:2*mp.pi**2*t**3*(-4*rad/(rad*rad+t*t)**5)*(1-1/(1+1/(rad*rad+t*t)**4)**2),
              [0,rad,4*rad,mp.inf])
    assert abs(a*rad**5 +mp.pi**2/3)<mp.mpf('1e-50')
    if rad >=8:
        assert abs(b*rad**13 +mp.pi**2/7)<mp.mpf('1e-6')

# Newton/Gauss: rapid normalized positive source ρ(r)=const*(1+r²)^-10.
# This has the same r^-20 tail as the SWY leading volumetric density.
norm=mp.pi**3/2*mp.beta(3,7)
cdf=lambda rad:mp.betainc(3,7,0,rad**2/(1+rad**2),regularized=True)
for rad in (1,3,9):
    # exact flux for derivative Coulomb convolution by radial Gauss theorem;
    # positive source gives nonzero limit despite strong pointwise decay.
    flux=cdf(mp.mpf(rad))
    assert 0<flux<1
    print('rapid-source normalized flux',rad,mp.nstr(flux,15))
assert 1-cdf(mp.mpf(9))<mp.mpf('1e-10')
# Difference of two normalized scales has a zero monopole, not a generic positive convolution.
assert abs(cdf(mp.mpf(16))-cdf(mp.mpf(8)))<mp.mpf('1e-10')

# Normal-phases and fixed tangent momentum: normalized real-Euclidean profile
# s³K₃(s)/8 has uniform upper bound 1; exact endpoint at s=0.
for a in [mp.mpf('.01'),mp.mpf('.1'),mp.mpf(1),mp.mpf(10)]:
    assert 0<a**3*mp.besselk(3,a)/8<=1
assert abs(mp.mpf('1e-10')**3*mp.besselk(3,mp.mpf('1e-10'))/8-1)<mp.mpf('1e-20')
print('Independent current, convolution and Euclidean profile checks passed.')
