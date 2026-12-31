"""Independent referee: source-connection, Fourier density and shrinking-circle tests.

These are scalar and finite-dimensional tests, not an RR quantum BCFT calculation.
"""
import sympy as s
import mpmath as mp
x,y,k,b=s.symbols('x y k b', positive=True)
Q=s.exp(2*s.pi*k*(s.I*x-y))
H=1+b/s.sqrt(y)
F=s.Function('F')(x,y)
A=lambda f:y*s.diff(f,x)
D=lambda f:y*s.diff(f,y)
Delta=lambda f:y**2*(s.diff(f,x,2)+s.diff(f,y,2))
d=-D(s.log(H))
Dh=lambda f:D(f)+d*f
Vh=lambda f:A(f)-s.I*Dh(f)
Uh=lambda f:A(f)+s.I*Dh(f)
actual=Uh(Vh(F))-s.I*Vh(F)
assert s.simplify(actual-H*Delta(F/H))==0
assert s.simplify((Uh(Vh(Q*H))-s.I*Vh(Q*H)))==0
assert s.simplify(Delta(Q*H)/(Q*b)-2*s.pi*k*s.sqrt(y)-s.Rational(3,4)/s.sqrt(y))==0

# The independent 4-dimensional transform uses partial fractions rather than
# the D383 Schwinger t,xi mixture.
r,ell,q=s.symbols('r ell q',positive=True)
target=ell**4/(r**2*(r**2+ell**2)**3)
partial=(1/r**2-1/(r**2+ell**2))/ell**2-1/(r**2+ell**2)**2-ell**2/(r**2+ell**2)**3
assert s.simplify(target-partial)==0
assert s.integrate(2*ell**4*r/(r**2+ell**2)**3,(r,0,s.oo))==s.Rational(1,2)
assert s.integrate(2*ell**4*r**3/(r**2+ell**2)**3,(r,0,s.oo))==ell**2/2
# Classical density tails: mass beyond radius R, not a pointwise bound.
R=s.symbols('R',positive=True)
assert s.simplify(s.integrate(2*ell**4*r/(r**2+ell**2)**3,(r,R,s.oo))-ell**4/(2*(R**2+ell**2)**2))==0

mp.mp.dps=40
# Gaussian Fourier identity for (r^2+ell^2)^-n / pi^2
def tf(n, q0, l):
    return 2*(q0/(2*l))**(n-2)*mp.besselk(n-2,q0*l)/mp.gamma(n)
def tf_pf(q0,l):
    return (4/q0**2-tf(1,q0,l))/l**2-tf(2,q0,l)-l*l*tf(3,q0,l)
def closed(v):
    return 4/v**2-4*mp.besselk(1,v)/v-2*mp.besselk(0,v)-v*mp.besselk(1,v)/2
for q0,l in [(mp.mpf('.03'),mp.mpf('1.3')),(mp.mpf('2.7'),mp.mpf('.16')),(mp.mpf('2.7'),mp.mpf('2.9'))]:
    assert abs(tf_pf(q0,l)-closed(q0*l))<mp.mpf('1e-34')
    # Direct independent one-dimensional radial Fourier integral,
    # angular average = 2 J_1(qr)/(qr).
    rad=lambda r: 2*l**4*r/(r**2+l*l)**3 * 2*mp.besselj(1,q0*r)/(q0*r)
    # beyond T: error bounded by tail mass < 3e-9 for T=50*l
    T=50*l
    nodes=[0,l]+[z for j in range(1,int(T*q0/mp.pi)+1) if (z:=mp.pi*j/q0)>l and z<T]+[T]
    numerical=sum(mp.quad(rad,[a,c]) for a,c in zip(nodes[:-1],nodes[1:]))
    tail=l**4/(2*(T*T+l*l)**2)
    assert abs(numerical-closed(q0*l))<tail*1.001+mp.mpf('1e-30')

# Escaping radii permit fixed total charge without uniform Fourier limits.
c=closed(mp.mpf(1))
for yy in [10,100,1000]:
    l=mp.sqrt(yy)
    assert abs(closed((1/l)*l)-c)<mp.mpf('1e-36')
assert 0<c<mp.mpf('.5')
# An exactly summable tower of masses n/R mimics the light winding tower:
# full moment per unit R after omitting n=0. Its value tends to zero,
# but the q^2 derivative diverges as R -> infinity.
q,R=s.symbols('q R',positive=True)
tower=s.pi*q*s.coth(s.pi*R*q)-1/R
assert s.series(tower,q,0,4).removeO().coeff(q,2)==s.pi**2*R/3
# Continuum tower at fixed q yields pi*q, nonanalytic as an even function.
assert s.limit(tower,R,s.oo)==s.pi*q
print('D383 independent dilaton conjugation, RR partial-fraction/radial transform, compact-tower nonuniformity: PASS')

# Neutral spin fusion reconstructed from parity without using the original
# enumeration: at fixed A+B=-e3, A3=B3=-1/2, and all other signs opposite.
# Even 10D chirality leaves an odd number of minus signs on the other four.
from itertools import product
from collections import Counter
mult=Counter()
for nd1,nd2,i1,i2 in product([-1,1],repeat=4):
    if [nd1,nd2,i1,i2].count(-1)%2==0: continue
    # B's two ND signs are -A's; dotted lift is + when they differ.
    lift=1 if nd1!=nd2 else -1
    mult[(i1+i2)//2]+=lift
assert mult=={-1:2,0:-4,1:2}
f=s.symbols('phi',real=True)
assert s.simplify(s.expand_complex(sum(v*s.exp(s.I*f*k0) for k0,v in mult.items()))-4*(s.cos(f)-1))==0
assert s.simplify(s.expand_trig((1-s.cos(2*f))*s.cos(f)-s.sin(2*f)*s.sin(f)))==0
# Expansion at Q=0 from the geometric series of 1/(1-u), avoiding the
# source's direct numerical digamma evaluation.
a0=s.symbols('a',positive=True)
n=s.symbols('n',positive=True,integer=True)
assert s.summation(1/(2*n**2),(n,1,s.oo))==s.pi**2/12
assert s.summation(1/(4*n**3),(n,1,s.oo))==s.zeta(3)/4
# For the geometry pole, R*log(1/eps), choose a new local coordinate t=c eps.
# Unsubtracted integral D(Q,t0/c) contains R log c; the common angular
# difference is unchanged for momentum-independent c, but absolute finite
# source still needs a retained-state normalization.
R,c0,t0=s.symbols('Residue c0 t0',positive=True)
assert s.simplify(-R*s.log(t0/c0)+R*s.log(t0)-R*s.log(c0))==0
# SWY (2.11) x_phys=pi sqrt(alpha'/2) x_tilde. With e^-S kinetic
# C_D L0 and S_mixed=-i/sqrt(2) x_tilde muSigmaMu, factorization has sign -
ap,cd,L0,qr=s.symbols('alphaPrime C_D L0 qr',positive=True)
position_rate=s.I*qr*s.pi*s.sqrt(ap/2)
mixed_rate=s.I/s.sqrt(2)
assert s.simplify(position_rate*mixed_rate/cd+s.pi*s.sqrt(ap)*qr/(2*cd))==0
print('D383 independent Ramond parity, angular coefficients, changed coordinate jet and SWY leading sewing sign: PASS')

# Closed all-n formula for the abstract bounded light-density bump.
n=s.symbols('n',integer=True,nonnegative=True)
I=2*s.gamma(n+4)/2**(n+4)-6*s.gamma(n+3)/2**(n+3)+3*s.gamma(n+2)/2**(n+2)
assert s.simplify(s.expand_func(I-s.gamma(n+2)*n*(n-1)/2**(n+3)))==0
delta=lambda n0:s.gamma(n0+2)*n0*(n0-1)/(2**(n0+6)*s.gamma(n0+s.Rational(3,2)))
assert [s.simplify(delta(i)) for i in range(5)]==[0,0,1/(40*s.sqrt(s.pi)),3/(70*s.sqrt(s.pi)),1/(21*s.sqrt(s.pi))]
print('D383 all-n protected row bump: PASS')
