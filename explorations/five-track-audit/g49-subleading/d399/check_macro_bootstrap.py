"""Independent checks for cusp coefficients, resolvent Mellin and M5 edge algebra."""
import itertools
import math
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 40

def laplace_kernel(n, y, m):
    z = 2 * mp.pi * n * y
    # u=v/sqrt(z); use scaled kernel to avoid exponential underflow.
    return 1/mp.sqrt(2*mp.pi*n)*mp.quad(
        lambda v: mp.exp(-z*(mp.cosh(v/mp.sqrt(z))-1))*m(v/mp.sqrt(z)),
        [0, 1, 3, 8, 16])

# Finite mixture with mass M0=1 (signed) and second moment M2=-2.
m = lambda u: 2*mp.cos(u)-mp.cos(2*u)
n=3
y=mp.mpf('1000')
M0, M2 = 1, -2
L = laplace_kernel(n,y,m)
pred = (M0 - (4*M2+M0)/(8*2*mp.pi*n*y))/(2*mp.sqrt(n))
assert abs(L-pred) < mp.mpf('2e-9')
# Signed Cauchy minus atom: m(0)=0, slope -a, controlled by t~sqrt(y).
for a in (mp.mpf('.4'),mp.mpf('1.3')):
    for n in (1,3):
        y=mp.mpf('1e5')
        observed = mp.sqrt(y)*laplace_kernel(n,y,lambda u:mp.exp(-a*u)-1)
        expected = -a/(2*mp.pi*n)
        assert abs(observed/expected-1)<mp.mpf('.003')
        # Exact two-sided spectral density normalized on R.
        assert abs(mp.quad(lambda t:a/(mp.pi*(t*t+a*a)),[-mp.inf,0,mp.inf])-1)<mp.mpf('1e-35')

# Mellin transform of mass resolvent, evaluated in log y coordinate.
alpha,beta,M=mp.mpf('2.3'),mp.mpf('4.8'),mp.mpf('1.7')
for t in (mp.mpf(0),mp.mpf('1.3'),mp.mpf('4.8')):
    s=alpha-mp.mpf('.5')-1j*t
    numeric=mp.quad(lambda u:mp.exp(s*u)/(1+M*mp.exp(u))**beta,[-70,-14,-3,0,3,14,70])
    exact=M**(-s)*mp.beta(s,beta-s)
    assert abs(numeric-exact)<mp.mpf('2e-16')
# Joint Gamma decay (power beta-1, exponent pi).
for t in (20,40):
    s=alpha-mp.mpf('.5')-1j*t
    ratio=abs(mp.beta(s,beta-s))*mp.exp(mp.pi*t)/(t**(beta-1))
    asym=2*mp.pi/mp.gamma(beta)
    assert abs(ratio/asym-1)<mp.mpf('.03')

# Independent strip check at fixed n, high t using uniform gamma times cosine.
for t in (30,60,120):
    n=1
    gam=mp.gamma(1j*t)
    # Verify leading oscillatory term and uniform absolute error at sample y.
    errors=[]
    for y in (1,mp.mpf('1.3'),mp.mpf('1.75'),2):
        z=2*mp.pi*n*y
        leading=mp.re(gam*(z/2)**(-1j*t))
        errors.append(abs(mp.besselk(1j*t,z)-leading)/abs(gam))
    # Error should become uniformly small on this fixed interval.
    assert max(errors)<mp.exp((4*mp.pi)**2/(4*t))-1+mp.mpf('1e-25')
    # Cosine norm average has deterministic lower bound.
    phase=mp.arg(gam)-t*mp.log(mp.pi*n)
    value=mp.quad(lambda u:mp.cos(phase-t*u)**2,[0,mp.log(2)])
    assert abs(value-mp.log(2)/2)<=1/(2*t)+mp.mpf('1e-35')

# M5 shape derivative, hyperbolic normal and rank-2 integral.
u,v=sp.symbols('u v', real=True)
q=((1-u)**2+(u*u+v*v-u)**2+u*u)/(v*v)
lap=v*v*(sp.diff(q,u,2)+sp.diff(q,v,2))
assert sp.simplify(lap-6*q-6)==0
assert sp.simplify(-v*sp.diff(q,u).subs(u,0)-2*(v+1/v))==0
# Exact HNF count and independent radial integral.
for N in range(1,16):
    reps=[(a,b,d) for a in range(1,N+1) if N%a==0 for d in [N//a] for b in range(d)]
    assert len(reps)==sum(d for d in range(1,N+1) if N%d==0)
for t,N in ((mp.mpf('.7'),1),(mp.mpf('1.3'),3)):
    val=2*mp.pi*mp.quad(lambda r:mp.exp(-2*mp.pi*t*N*mp.cosh(r))*mp.sinh(r),[0,1,3,7])
    assert abs(val/(mp.exp(-2*mp.pi*t*N)/(t*N))-1)<mp.mpf('1e-33')

# Saturation for rational t^2 and irrational t represented by exact test P Q.
for t2 in (Fraction(1,4),Fraction(1),Fraction(2),Fraction(9,4),Fraction(16)):
    sats=[]
    for a,b,c,d in itertools.product(range(-3,4),repeat=4):
        if a*b+c*d!=1: continue
        PQ=Fraction(a*a+t2*d*d,t2)*(c*c+t2*b*b)
        assert PQ>=1
        if PQ==1: sats.append((a,b,c,d))
    assert sorted(sats)==[(-1,-1,0,0),(0,0,-1,-1),(0,0,1,1),(1,1,0,0)]
# f=2(v+1/v) gives 8y(1+t^-2) K1 in the unweighted B expression;
# the full edge derivative is twice that.
for t in (mp.mpf('.6'),mp.mpf('1.0'),mp.mpf('2.2')):
    y=mp.mpf('100')
    edge_scaled=16*y*(1+t**-2)*mp.exp(2*mp.pi*y)*mp.besselk(1,2*mp.pi*y)
    leading=8*mp.sqrt(y)*(1+t**-2)
    assert abs(edge_scaled/leading-1)<mp.mpf('.001')
print('macro bootstrap: finite spectrum, Cauchy tail, Mellin decay, strip normalization and M5 edge checks passed')
