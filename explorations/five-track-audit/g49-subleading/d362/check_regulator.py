"""Scalar evanescent/forest diagnostic and tangent/normal anomaly polynomial.
No claim of an actual M5 evanescent numerator."""
import sympy as s
import mpmath as mp
pT,qT,pN,qN=s.symbols('p1T p2T p1N p2N')
I=(qN-qT+(pT-pN)**2/4)/48
inflow=(qT+qN+pT*pN-(pT+pN)**2/4)/48
assert s.simplify(I+inflow-qN/24)==0
assert s.simplify(I+inflow-qN/24)==0
print('world tensor anomaly + linear C/I8 inflow = p2(N)/24; cubic inflow required')
e,m,mu=s.symbols('e m mu',positive=True)
# Euclidean zero winding 6-2eps dimensional UV log (IR regulator m>0).
Ieps=mu**(2*e)*(4*s.pi)**(-3+e)*s.gamma(e)*(m*m)**(-e)/2
assert s.simplify(s.limit(e*Ieps,e,0)-1/(128*s.pi**3))==0
y,A=s.symbols('y A', positive=True)
E2_1=2*s.pi**2*s.exp(-2*s.pi*y)*(1+1/(2*s.pi*y))
J1=E2_1/(4*s.pi**3*A)
coef=s.simplify(J1/(128*s.pi**3))
assert s.simplify(coef-s.exp(-2*s.pi*y)*(1+1/(2*s.pi*y))/(256*s.pi**4*A))==0
print('evanescent neutral local subgraph × winding tadpole charge-one coefficient:',coef)
# Check the nonzero Fourier tadpole via Poisson over m. n=w=1 saddle terms
# in both signed sectors. For A arbitrary, |W|² = A/y |n tau + w|²,
# E2 Fourier coefficient from sum over nonzero k=1 factors.
mp.mp.dps=45
for yy in [mp.mpf('1.2'),mp.mpf('2.7')]:
    expected=2*mp.pi**2*mp.exp(-2*mp.pi*yy)*(1+1/(2*mp.pi*yy))
    # Shifted row n=1; Fourier transform of y²/(u²+y²)², two signs of n.
    actual=2*mp.quadosc(lambda u:yy**2*mp.cos(2*mp.pi*u)/(u*u+yy*yy)**2,[0,mp.inf],omega=2*mp.pi)*2
    assert abs(actual-expected)<mp.mpf('1e-38')
print('independent oscillatory quadrature of E2 Fourier coefficient passes')
# sixD 4,6 amplitudes and required one-loop p scaling based on dimension.
for n,coupling_power in [(4,2),(6,3)]:
    canonical=6-2*n
    required=canonical+6*coupling_power
    assert required==(10 if n==4 else 12)
print('uncompactified power-counting p10 four-leg / p12 six-leg one-loop logarithmic order')
