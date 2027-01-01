"""Independent hostile checks of D391 modular cusp argument.
Proxy Weyl spectrum only; no claim to measure actual eigenvalues."""
from math import gcd
import numpy as np
import mpmath as mp
import sympy as sp

mp.mp.dps=65

def f(z,m):
    x,y=z.real,z.imag
    return 2*mp.cos(2*mp.pi*m*x)*mp.exp(-2*mp.pi*m*y-mp.exp(-y*y)/y**2)/mp.sqrt(y)

def bezout(c,d):
    # Solve ad-bc=1; general Euclid handles d<0.
    def egcd(a,b):
        if not b: return a,1,0
        g,x,y=egcd(b,a%b)
        return g,y,x-(a//b)*y
    g,a,minusb=egcd(d,c)
    assert g==1 and a*d+minusb*c==1
    return a,-minusb

def p(z,m=2,C=7,D=25):
    z=z-mp.nint(z.real)
    rest=mp.mpf(0)
    for c in range(1,C+1):
        for d in range(-D,D+1):
            if gcd(c,d)!=1: continue
            a,b=bezout(c,d)
            w=(a*z+b)/(c*z+d) # use actual complex Möbius, not rational Re formula
            assert w.imag>0
            rest+=f(w,m)
    return f(z,m),rest

for z in (mp.mpc('0.493','0.88'),mp.mpc('-0.22','1.37')):
    F=sum(p(z))
    # independent full Mobius evaluate
    assert abs(F-sum(p(-1/z))) < mp.mpf('1e-59')
    assert abs(F-sum(p(z+1))) < mp.mpf('1e-59')
    assert abs(F-sum(p(-z.conjugate()))) < mp.mpf('1e-59')

# Direct shifted Gaussian bound; crude standard estimate 1+2*sum exp[-(j-1/2)^2] <4.
g_bound=1+2*mp.fsum(mp.exp(-(mp.mpf(j)-mp.mpf('.5'))**2) for j in range(1,40))
assert g_bound<4
for y in (mp.mpf('1.0'),mp.mpf('4'),mp.mpf('11'),mp.mpf('30')):
    for x in (mp.mpf('.01'),mp.mpf('.4999'),mp.mpf('-.25')):
        _,rest=p(mp.mpc(x,y))
        bound=8*mp.e*mp.exp(-y*y/2)/(1-mp.exp(-15*y*y/2))
        assert abs(rest)<=bound
# Derivative bound follows uniformly from complexification quadratic form;
# test it at moderate c,d and complex shifts of x,y, not holomorphic z.
for yy in (mp.mpf('1'),mp.mpf('5'),mp.mpf('30')):
    xx=mp.mpf('.21')
    rho=mp.mpf('.02')
    for c in (1,3,30):
        for d in (-100,-1,0,100):
            q0=((c*xx+d)**2+c*c*yy*yy)/yy
            for th in (0,1,2):
                dz=rho*mp.exp(1j*th)
                dx=-rho*mp.exp(1j*(th+.4))
                X=xx+dx; Y=yy+dz
                w=((c*X+d)**2+c*c*Y**2)/Y
                assert mp.re(w*w)>q0*q0/2
# Independent B0 Gaussian change of variables, and contour-shift bound on complex y.
for s in (mp.mpf('.2'),mp.mpf('1'),mp.mpf('13')):
    via_normal=2/mp.sqrt(2*mp.pi)*mp.quad(lambda u:mp.exp(-u*u/2)/mp.sqrt(1+u*u/(4*s)),[0,1,4,12])
    exact=mp.sqrt(2*s/mp.pi)*mp.exp(s)*mp.besselk(0,s)
    assert abs(via_normal-exact)<mp.mpf('1e-32')
    assert 0<=1-exact<=1/(8*s)
for r in (mp.mpf('1'),mp.mpf('15'),mp.mpf('80')):
    y=mp.mpc('0.9','.04')
    th=mp.mpf('.15')
    a=y.real*mp.cos(th)-abs(y.imag)*mp.sin(th)
    assert abs(mp.besselk(1j*r,2*mp.pi*y))<=mp.exp(-r*th)*mp.besselk(0,2*mp.pi*a)

# Weyl proxy j -> sqrt(24j). Not a copy of polylog expression:
# f(u)=u^-3/2 (1-exp(-a*u)) positive and strictly decreasing,
# integral_0^inf f = 2 sqrt(pi*a). Direct finite sum with integral tail brackets.
C=12/24**1.5
for s in (100.,1e4,1e6):
    a=12/s
    n=200000
    j=np.arange(1,n+1,dtype=np.float64)
    summ=C*np.sum(-np.expm1(-a*j)*j**-1.5)
    # exact integral of u^-3/2 (1-exp(-a*u)) by integration by parts
    tail=lambda b: float(C*(2*(-mp.expm1(-a*b))/mp.sqrt(b)+2*mp.sqrt(mp.pi*a)*mp.erfc(mp.sqrt(a*b))))
    lo=(summ+tail(n+1))*s**.5
    hi=(summ+tail(n))*s**.5
    limit=np.sqrt(np.pi/2)
    # Full monotone integral estimate: error <= C*2*a before multiplying sqrt(s).
    assert hi<=limit+2e-11
    assert lo>=limit-2*C*a*s**.5-2e-11
    print('Weyl proxy bracket',s,lo,hi,'limit',limit)
assert abs(lo-limit)<.003

# Exact coefficient sign and factor by Laplacian.
x,y=sp.symbols('x y',real=True,positive=True)
n=sp.symbols('n',integer=True,positive=True)
I=sp.I
Q=sp.exp(2*sp.pi*n*(I*x-y))
F=Q/y**sp.Rational(1,2)
Delta=lambda g:y*y*(sp.diff(g,x,2)+sp.diff(g,y,2))
assert sp.simplify(Delta(F)-Q*(2*sp.pi*n*sp.sqrt(y)+sp.Rational(3,4)/sp.sqrt(y)))==0

# Finite spectral moment identifiability, independent two-prime synthetic points:
# cardinal interpolation uses tensor-product polynomial algebra.
p2,p3=sp.symbols('p2 p3')
points=[(sp.Rational(1,2),sp.Rational(-1,2)),(sp.Rational(1,2),1),(-1,1),(-1,-1)]
for k,a in enumerate(points):
    L=sp.Integer(1)
    for j,b in enumerate(points):
        if k==j: continue
        c=0 if a[0]!=b[0] else 1
        z=(p2,p3)[c]
        L *= (z-b[c])/(a[c]-b[c])
    assert [L.subs({p2:b[0],p3:b[1]}) for b in points]==[int(j==k) for j in range(len(points))]
# This does not certify actual Hecke eigenforms; proof uses Stone-Weierstrass.
print('Independent modular review checks passed.')
