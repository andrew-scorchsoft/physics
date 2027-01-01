#!/usr/bin/env python3
"""Exact moments and independent quadrature for the regular retained h endpoint."""
import mpmath as mp
import sympy as s
mp.mp.dps=45
# Scaled SWY body: u=h/sqrt(a), t=sqrt(a)*R. Integrating u first yields gamma.
n=2
C=mp.gamma(n+3)/(2*mp.gamma(n+mp.mpf('1.5')))
assert mp.almosteq(C,32/(5*mp.sqrt(mp.pi)))
def moment(p):
    return mp.gamma(3-p)*mp.gamma(n+mp.mpf('1.5')+p/2)/(2*mp.gamma(n+mp.mpf('1.5')))
# Independent use of t, Z=ut; perform u integration in each ray by
# exponential integrals, compare log coefficients without subtracting huge inverses.
def D1(x):
    # u²*(u^-1 - (u+x)^-1)= x u/(u+x)
    def j(t):return x/t-x*x*mp.exp(x*t)*mp.e1(x*t)
    return mp.quad(lambda t:t**(2*n+5)*mp.exp(-t*t)*j(t), [0,1,4,10,mp.inf])/mp.gamma(n+mp.mpf('1.5'))
def D2(x):
    # u²*(u^-2-(u+x)^-2)=2x/(u+x)-x²/(u+x)^2.
    def j(t):
        E=mp.exp(x*t)*mp.e1(x*t)
        return 2*x*E-x*x*(1/x-t*E)
    return mp.quad(lambda t:t**(2*n+5)*mp.exp(-t*t)*j(t),[0,1,4,10,mp.inf])/mp.gamma(n+mp.mpf('1.5'))
for x in [mp.mpf('1e-3'),mp.mpf('1e-5'),mp.mpf('1e-8')]:
    a=(x*moment(2)-D1(x))/(x*x*mp.log(1/x));b=D2(x)/(x*mp.log(1/x));print('x',mp.nstr(x),'D1 log',mp.nstr(a/C,12),'D2 log',mp.nstr(b/(2*C),12))
assert abs(a/C-1)<mp.mpf('.1') and abs(b/(2*C)-1)<mp.mpf('.1')
# p in (2,3): the regular near-u=0 constant gives exact coefficient
p=s.Rational(5,2);coef=s.simplify(2/((p-1)*(p-2)*(3-p)));assert coef==s.Rational(16,3)
# Integral direct with substitution v=w/(1-w), cancellation-stable difference.
p_mp=mp.mpf('2.5')
I=mp.quad(lambda v:v**(2-p_mp)*(-mp.expm1(-p_mp*mp.log1p(1/v))),[0,1,10,mp.inf]);assert abs(I-mp.mpf(16)/3)<mp.mpf('1e-18')
# Shape/general normalization independent t and Z proof; check four moments.
for p in [mp.mpf('0'),mp.mpf('0.5'),mp.mpf('1'),mp.mpf('2')]:
    got=mp.quad(lambda t: t**(2*n+2+p)*mp.exp(-t*t),[0,1,4,mp.inf])*mp.gamma(3-p)/mp.gamma(n+mp.mpf('1.5'))
    assert abs(got/moment(p)-1)<mp.mpf('1e-35')
print('All retained endpoint tests passed; p=5/2 coefficient',coef)
