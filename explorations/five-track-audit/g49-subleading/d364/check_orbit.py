#!/usr/bin/env python3
"""Charge-one primitive Poincare orbit, contour and compensated-neutral bounds."""
import mpmath as mp
import sympy as s
mp.mp.dps=50
pi=mp.pi
a=4*pi+1;b=4*pi+3;B=40*pi;C=4*pi
# Nonzero-mode monomial kernel against direct convergent real integral (s=2, y=1, q=1).
y=mp.mpf(1);sp=mp.mpf(2)
num=mp.quadosc(lambda x:(y/(x*x+y*y))**sp*mp.cos(2*pi*x),[0,mp.inf],omega=2*pi)*2
formula=2*mp.sqrt(pi)/mp.gamma(sp)*y**(1-sp)*(pi*y)**(sp-mp.mpf('.5'))*mp.besselk(sp-mp.mpf('.5'),2*pi*y)
assert abs(num-formula)<mp.mpf('1e-40')
# Core contour integral: d/dz exp(-pi z^2)/z gives -2pi Gaussian.
z=mp.mpc(0,1)
J=mp.quad(lambda t:mp.exp(-pi*(t+z)**2)/(t+z)**2,[-mp.inf,0,mp.inf])
assert abs(J+2*pi)<mp.mpf('1e-45')
L=pi*(b-a)/2
C0=1/(2*a*mp.e) # uniform bound for S[F]

def scaled_F1(y):
    # y^(1/2) e^(2 pi y) times the q=1 Fourier integral of F.
    # Completed-square contour t = -iy + sqrt(y)(x+i).
    y=mp.mpf(y);sy=mp.sqrt(y)
    def fun(x):
        z=x+1j;u=1/(sy*z*(-2j+z/sy))
        return y*mp.exp(-pi*z*z)*u*(mp.expm1(-a*u)-mp.expm1(-b*u))
    return mp.re(mp.quad(fun,[-mp.inf,0,mp.inf]))

def q_tail_bound(y):
    # q>=2, shift to -iy/q². |u|<= 16/(15 q² y); Re u>0 on contour.
    # |exp(-a u)-exp(-b u)|<= (b-a)|u|.  mu(q) bounded by 1.
    # scaled |I_q| <= (b-a)(16/15)^2 q^-5/y e^[-pi y(q²+q^-2-2)]
    # for q>=2, exponent >= pi y (q²-2); sum q^-5 <= zeta(5)-1.
    return (b-a)*(mp.mpf(16)/15)**2/y*(mp.zeta(5)-1)*mp.exp(-2*pi*y)

def compensation_bound(y):
    # y^(1/2)e^(2pi y) times all q contribution, uniform k=1 bound.
    # B_eff=B exp(-C/y). Use mu<=1, 1/q<=1,
    # e^-B_eff q² y <= e^-B_eff y exp[-3 B_eff y(q-1)] for q>=1.
    y=mp.mpf(y);Be=B*mp.exp(-C/y)
    return C0*y*mp.sqrt(pi/Be)*mp.exp(-(Be-2*pi)*y)/(1-mp.exp(-3*Be*y))

print('limit =',mp.nstr(L,20))
for y in [8,16,32,64,128,256,1024,4096,16384,65536]:
    v=scaled_F1(y); err=q_tail_bound(y); comp=compensation_bound(y)
    print(y,'scaled q1=',mp.nstr(v,18),'all q>=2 error <',mp.nstr(err,4),'comp error <',mp.nstr(comp,4))
    assert err>=0 and comp>=0
assert abs(scaled_F1(65536)-L)<mp.mpf('.15')
# Check exact rational leading coefficients for same-opposite-chirality derivative ladder.
y=s.symbols('y',positive=True);r=s.symbols('r')
f=y**(-r)*s.exp(-2*s.pi*y)
# B_n on positive charge k=1 after Fourier coefficient substitution.
def anti(f,n):return s.pi*y*f+y*s.diff(f,y)/2+n*f/2
assert s.simplify(anti(f,0)+r*f/2)==0
assert s.simplify(anti(anti(f,0),1)-r*(r-1)*f/4)==0
for rr,coef in [(0,0),(1,0),(s.Rational(1,2),-s.Rational(1,16))]:
    assert s.simplify(anti(anti(f.subs(r,rr),0),1)-coef*f.subs(r,rr))==0
print('all orbit kernel, contour coefficient and anti-soft exact checks PASS')
