"""D391 mathematical controls, not a physical D3 amplitude computation."""
from math import gcd
import mpmath as mp
import sympy as sp
mp.mp.dps = 80

# Exact bottom-row parametrisation. c=d=0 never occurs; c=0 identity
# coset represented separately. Re gamma(z)=a/c−(cx+d)/(c*den).
def seed(x, y, m=1):
    return 2 * mp.cos(2*mp.pi*m*x)/mp.sqrt(y) * mp.exp(-2*mp.pi*m*y-mp.exp(-y*y)/y**2)

def pseries(x, y, C=7, D=18, m=1, rest_only=False):
    x = x - mp.floor(x + mp.mpf('0.5'))
    ret = mp.mpf('0') if rest_only else seed(x,y,m)
    for c in range(1,C+1):
        for d in range(-D,D+1):
            if gcd(c,d)!=1:
                continue
            a = pow(d,-1,c) if c>1 else 0
            v = c*x+d
            den = v*v+c*c*y*y
            w = den/y
            re = mp.mpf(a)/c - v/(c*den)
            ret += 2*mp.cos(2*mp.pi*m*re)*mp.sqrt(w)*mp.exp(-2*mp.pi*m/w-w*w*mp.exp(-1/w**2))
    return ret

def err_bound(y, C=7, D=18):
    # sqrt(w)*exp(-w²/2)≤1, so |image|≤2e exp(-w²/2).
    # Gaussian d sum ≤1+2*exp(-1/4)/(1-exp(-2))<4.
    # For c>C, consecutive terms decay at most ratio at c=C+1.
    c=C+1
    ctail = 8*mp.e*mp.exp(-mp.mpf(c**4)*y*y/2)/(1-mp.exp(-mp.mpf((c+1)**4-c**4)*y*y/2))
    # For |d|>D at c≤C, |cx+d|≥|d|−C/2 since x reduced.
    a=mp.mpf(D+1)-mp.mpf(C)/2
    assert a>0
    dtail=4*mp.e*C*mp.exp(-a*a)/(1-mp.exp(-2*a-1))
    return ctail+dtail

for x,y in [(mp.mpf('0.13'),mp.mpf('0.91')),(mp.mpf('0.27'),mp.mpf('1.32'))]:
    Sx,Sy=-x/(x*x+y*y),y/(x*x+y*y)
    F=pseries(x,y)
    e=err_bound(y)+err_bound(Sy)
    assert abs(F-pseries(Sx,Sy)) <= e+mp.mpf('1e-74')
    assert abs(F-pseries(x+1,y)) < mp.mpf('1e-74')
    assert abs(F-pseries(-x,y)) < mp.mpf('1e-74')
    print('Poincare S/T/reflection residual', mp.nstr(abs(F-pseries(Sx,Sy)),6), 'truncation bound',mp.nstr(e,6))

# Uniform nonidentity bound sharpened by geometric c summation.
def remainder_bound(y):
    return 8*mp.e*mp.exp(-y*y/2)/(1-mp.exp(-15*y*y/2))
for y0 in (3,6,16,24):
    y=mp.mpf(y0)
    for j in range(5):
        x=mp.mpf(j)/5
        assert abs(pseries(x,y,rest_only=True)) <= remainder_bound(y)
    # Fourier quadrature of nonidentity part; finite samples exact for identity
    # term at n=0..3. We do not claim these samples integrate the analytic tail
    # exactly: the proven uniform bound already bounds the true tail integral.
    N=16
    for n in range(4):
        R=sum(pseries(mp.mpf(j)/N,y,rest_only=True)*mp.exp(-2j*mp.pi*n*j/N) for j in range(N))/N
        assert abs(R) <= remainder_bound(y)
        if y>=16:
            if n==1:
                scaled=mp.exp(-mp.exp(-y*y)/y**2)+R*mp.sqrt(y)*mp.exp(2*mp.pi*y)
                assert abs(scaled-mp.exp(-mp.exp(-y*y)/y**2)) <= remainder_bound(y)*mp.sqrt(y)*mp.exp(2*mp.pi*y)
                print('y',y0,'scaled target coefficient',mp.nstr(scaled,12))
            if n==0:
                if y>=24:
                    assert abs(R*mp.exp(4*mp.pi*y)) < mp.mpf('1e-15')

# Bessel Gaussian approximation: uniform analytic bound proved in note;
# spot checks at low and high order/argument via independent Bessel integral.
for z in (mp.mpf('0.8'),mp.mpf('8'),mp.mpf('40')):
    for r in (mp.mpf('0'),mp.mpf('2'),mp.mpf('12'),mp.mpf('60')):
        B=mp.sqrt(2*z/mp.pi)*mp.exp(z)*mp.re(mp.besselk(1j*r,z))
        gaussian=mp.exp(-r*r/(2*z))
        assert abs(B-gaussian) <= 1/(8*z)+mp.mpf('1e-70')

# Proxy Weyl spectrum r_j=√(24j), not actual eigenvalues. The exact sum
# w_j(1−exp(−r_j²/(2z))) is a polylog, as independently implied by
# the Abelian tail argument N(R)~R²/24. Its scaled limit is √(π/2).
w=12/mp.mpf(24)**mp.mpf('1.5')
for z in (mp.mpf(100),mp.mpf(10000),mp.mpf(1000000)):
    deficit=w*(mp.zeta(mp.mpf('1.5'))-mp.polylog(mp.mpf('1.5'),mp.exp(-12/z)))
    scaled=mp.sqrt(z)*deficit
    print('proxy sqrt(z) deficit',z,mp.nstr(scaled,13),'expected',mp.nstr(mp.sqrt(mp.pi/2),13))
assert abs(scaled-mp.sqrt(mp.pi/2)) < mp.mpf('0.003')

# Exact algebra of finite leading-charge subtraction. Synthetic Hecke
# coordinates, no claim that these are actual eigenforms. λ4=λ2²−1.
x=sp.symbols('x')
vec=lambda t: sp.Matrix([1,t,t*t-1])
V=sp.Matrix.hstack(*(vec(t) for t in [sp.Rational(-1),sp.Rational(0),sp.Rational(1)]))
assert V.det()!=0
weights=[sp.Rational(2,7),sp.Rational(3,11),sp.Rational(5,13)]
M=sum((a*vec(t) for a,t in zip(weights,[sp.Rational(1,3),sp.Rational(-2,5),sp.Rational(7,8)])),sp.zeros(3,1))
beta=V.inv()*M
assert V*beta==M
# Prime-power recurrence polynomials are monic and triangular, so span
# all single-prime polynomial moments, and tensor products span multi-prime.
p=[sp.Integer(1),x]
for a in range(1,8): p.append(sp.expand(x*p[-1]-p[-2]))
assert all(sp.Poly(f,x).degree()==i and sp.Poly(f,x).LC()==1 for i,f in enumerate(p))
y, a = sp.symbols('y a', positive=True)
f = y**(-sp.Rational(1,2))*sp.exp(-a*y)
assert sp.simplify(y*y*(sp.diff(f,y,2)-a*a*f) - sp.exp(-a*y)*(a*sp.sqrt(y)+sp.Rational(3,4)/sp.sqrt(y)))==0
print('All D391 modular checks passed.')
