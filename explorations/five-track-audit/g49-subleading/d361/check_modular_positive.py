#!/usr/bin/env python3
"""Analytic bounds + independent numerical tests of the D361 spectral model.
Uses only mpmath and standard library. Numerical samples do not replace proofs.
"""
import math
from fractions import Fraction as F
import mpmath as m
m.mp.dps=50
pi=m.pi

# Global inequality constants.
a0=m.sqrt(3)/2
t0=m.exp(-pi*m.sqrt(3))
B=4*t0/(1-t0)**2
Emax=1+240*m.mpf('1.203')*t0*(1+4*t0+t0*t0)/(1-t0)**4
C=2*a0**(-m.mpf('.5'))*t0*m.exp(24*t0/(1-t0))*Emax**3
lo=pi/4*(pi/3-1/m.e-B/a0-m.mpf('.1')*C/a0)
hi=pi/4*(pi/3-m.log(a0)/a0+B/a0+m.mpf('.1')*C/a0)
L2=m.zeta(4)+2*m.zeta(4)/a0**4+pi/2*m.zeta(3)/a0**3
Xlo=8**(-m.mpf(1)/510)
w0=8/pi**2
b=(pi**2/12-w0)/(1-w0)
print('Analytic bounds:',*[float(z) for z in (B,C,lo,hi,L2,Xlo,b)])
assert C<m.mpf('.126') and lo>m.mpf('.50') and hi<m.mpf('.981')
assert L2<8 and Xlo>m.mpf('.9959')
assert b<lo and hi<Xlo
assert 1+m.log(pi/3)-B>m.mpf('1.028')
# Uniform positivity of oscillator weights.
assert (lo-b)/(1-b)>0 and (hi/Xlo-b)/(1-b)<1

def T(a,b):
    c=-a-b
    return -2/pi**2*sum(m.gamma(-q)*m.gamma(-r)/m.gamma(1-q-r)
                           for q,r in ((a,b),(b,c),(c,a)))
def P1(a,b):
    return (1/(1-a)+1/(1-b)+1/(1+a+b)-1)/2
# Actual disk forward and first massive pole at generic angles.
for a in [m.mpf('.21'),m.mpf('-.43'),m.mpc('.3','.4'),m.mpc('.7','.13')]:
    r=m.mpf('1e-18')
    disk=(T(a,r)+T(a,-r))/2
    tan=m.tan(pi*a/2)/(pi*a/2)
    assert abs(disk-tan)<m.mpf('1e-26')
    assert abs(P1(a,0)-1/(1-a*a))<m.mpf('1e-45')
    series=m.nsum(lambda n:8/pi**2/((2*n+1)**2-a*a),[0,m.inf])
    assert abs(series-tan)<m.mpf('1e-45')
for bh in [m.mpf('-.35'),m.mpf('-.81'),m.mpc('-.2','.3')]:
    d=m.mpf('1e-18')
    res=d*(T(1+d,bh)-T(1-d,bh))/2
    resP=d*(P1(1+d,bh)-P1(1-d,bh))/2
    assert abs(res+4/pi**2)<m.mpf('1e-30')
    assert abs(res-w0*resP)<m.mpf('1e-30')
print('Disk forward, first-level angular residues, partial fractions pass.')

def divpow(n,p):
    return sum(m.mpf(d)**p for d in range(1,n+1) if n%d==0)

def Erat(z,s,N=25):
    """E_s/y^s, lattice Poisson series; only used for s=12.5."""
    x,y=z.real,z.imag
    phi=m.sqrt(pi)*m.gamma(s-m.mpf('.5'))*m.zeta(2*s-1)/(m.gamma(s)*m.zeta(2*s))
    A=2*pi**s/(m.gamma(s)*m.zeta(2*s))
    return 1+phi*y**(1-2*s)+2*A*y**(m.mpf('.5')-s)*sum(
        n**(s-m.mpf('.5'))*divpow(n,1-2*s)*m.besselk(s-m.mpf('.5'),2*pi*n*y)*m.cos(2*pi*n*x)
        for n in range(1,N+1))

def fH(z,N=25):
    y=z.imag
    q=m.exp(2j*pi*z)
    D=q*m.fprod([(1-q**n)**24 for n in range(1,N+1)])
    e4=1+240*sum(divpow(n,3)*q**n for n in range(1,N+1))
    f=pi*y/3-m.log(y)-4*sum(m.log(abs(1-q**n)) for n in range(1,N+1))
    H=y**(-m.mpf('.5'))*2*m.re(D*m.conj(e4**3))/Erat(z,m.mpf('12.5'),N)
    return f,H

def lattice_moments(z,P=512, N=10, jmax=8):
    # Primitive modulo sign. Finite test only; analytic proof covers infinite tail.
    entries=[]
    for n in range(0,N+1):
        for p in range(-N,N+1):
            if n==0 and p<=0:continue
            if math.gcd(p,n)!=1:continue
            entries.append(z.imag/abs(p+n*z)**2)
    vmax=max(entries)
    a=[v/vmax for v in entries]
    Z=sum(v**P for v in a)
    return [sum(v**(P+j) for v in a)/Z*vmax**j for j in range(jmax+1)]

def moments(z, eps):
    f,H=fH(z)
    r=pi/4*(f+eps*H)
    E=lattice_moments(z)
    X=E[1]
    W=(r/X-b)/(1-b)
    assert 0<W<1
    vals=[E[j]*(W+(1-W)/(1-w0)*8/pi**2*((1-2**(-2*j-2))*m.zeta(2*j+2)-1)) for j in range(9)]
    assert abs(vals[0]-1)<m.mpf('1e-45') and abs(vals[1]-r)<m.mpf('1e-45')
    return f,H,X,W,vals

# Representative interior, circular seam, elliptic points, cusp.
for z in [m.mpc(0,1),m.mpc('.5',a0),m.mpc('.37','1.2'),m.mpc('-.42','2.7'),m.mpc('.2','12')]:
    for eps in [m.mpf('-.1'),m.mpf(0),m.mpf('.1')]:
        f,H,X,W,mm=moments(z,eps)
        assert lo<mm[1]/z.imag<hi and Xlo<X/z.imag<=1
        # Scaling v by y controls conditioning; test leading minors of matrices.
        d=[v/z.imag**j for j,v in enumerate(mm)]
        for h in ([*d],d[1:],[d[i]-d[i+1] for i in range(8)],
                 [d[i+1]-d[i+2] for i in range(7)]):
            for n in range(1,4):
                assert m.det(m.matrix([[h[i+j] for j in range(n)] for i in range(n)]))>0
    print('z=',z,'X/y=',m.nstr(X/z.imag,8),'W=',m.nstr(W,8))
# Check modular invariance independently by S and T, at interior point.
z=m.mpc('.31','1.23')
ref=moments(z,m.mpf('.1'))
for z1 in [z+1,-1/z]:
    # Need more theta q terms at transformed smaller y.
    f,H=fH(z1,45)
    assert abs(f-ref[0])<m.mpf('1e-40') and abs(H-ref[1])<m.mpf('1e-25'),(z1,f,H,ref[:2])
    X=lattice_moments(z1,N=14)[1]
    assert abs(X-ref[2])<m.mpf('1e-40')
print('Representative moments, matrix positivity and modular transformations pass.')

# Independent Fourier sampling built from one precomputed Bessel lattice
# denominator and q products. Avoid repeated expensive Bessel evaluation.
for y in [m.mpf(3),m.mpf(7),m.mpf(12)]:
    s=m.mpf('12.5'); M=32
    ph=m.sqrt(pi)*m.gamma(s-m.mpf('.5'))*m.zeta(2*s-1)/(m.gamma(s)*m.zeta(2*s))
    cn=[2*2*pi**s/(m.gamma(s)*m.zeta(2*s))*y**(m.mpf('.5')-s)
        *n**(s-m.mpf('.5'))*divpow(n,1-2*s)*m.besselk(s-m.mpf('.5'),2*pi*n*y) for n in range(1,8)]
    f1=0; H1=0; H0=0
    for j in range(M):
        theta=2*pi*j/M
        q=m.exp(-2*pi*y+1j*theta)
        D=q*m.fprod((1-q**n)**24 for n in range(1,12))
        e4=1+240*sum(divpow(n,3)*q**n for n in range(1,12))
        den=1+ph*y**(1-2*s)+sum(c*m.cos((n+1)*theta) for n,c in enumerate(cn))
        H=y**(-m.mpf('.5'))*2*m.re(D*m.conj(e4**3))/den
        # Remove τ-independent f terms explicitly to avoid cancellation.
        f=-4*sum(m.log(abs(1-q**n)) for n in range(1,12))
        H1+=H*m.cos(theta)/M
        H0+=H/M
        f1+=f*m.cos(theta)/M
    expect=m.exp(-2*pi*y)
    assert abs(H1/expect*m.sqrt(y)-1)<m.mpf('1e-5')
    # at y=12 tiny f1 at precision 50 yields ~1e-17 relative; tolerance generous
    assert abs(f1/expect/2-1)<m.mpf('1e-12')
    assert abs(H0)<m.mpf(10000)*y**(-m.mpf('.5'))*expect**2
    print('Fourier y=',y,'f1/e=',m.nstr(f1/expect,16),'H1 sqrt(y)/e=',m.nstr(H1/expect*m.sqrt(y),16))
print('All checks passed.')
