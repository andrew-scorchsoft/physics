#!/usr/bin/env python3
"""D359 arbitrary-angle mixed annulus with actual tower; restricted source-only diagnostic."""
import numpy as np
import mpmath as mp
from scipy.special import zeta
from scipy.integrate import quad
from scipy.special import gamma
import sympy as s
mp.mp.dps=55

def Z(J,K,L):
    q=mp.exp(-mp.pi*L)
    t=lambda k,x=0: mp.jtheta(k,mp.pi*x,q)
    # shift from tau/2 to theta4 is entire here, avoids magnitude at large L.
    # eta factors via theta1'(0)=2 pi eta^3
    eta6=(mp.diff(lambda x:t(1,x),0)/(2*mp.pi))**2
    return -t(1,1j*L*J)**2*t(4,1j*L*K)**2/(eta6*t(4,1j*L*(K+J))*t(4,1j*L*(K-J)))
for L in map(mp.mpf,['.35','.8','1.8']):
    q=mp.exp(-mp.pi*L)
    expected=4*mp.pi**6*L**6*mp.jtheta(2,0,q)**4*mp.jtheta(3,0,q)**4
    # Taylor extraction with mp derivative independently evaluates exact theta ratio
    def Z4(K): return mp.diff(lambda J:Z(J,K,L),0,4)/mp.factorial(4)
    Z42=mp.diff(Z4,0,2)/mp.factorial(2)
    assert abs(Z42/expected-1)<mp.mpf('1e-40')
    for K in map(mp.mpf,['.03','-.07','.12']):
        z2=mp.diff(lambda J: Z(J,K,L),0,2)/2
        assert abs(z2/(4*mp.pi**2*L**2)-1)<mp.mpf('1e-40')
    print('theta ratio exact J^4K^2 coefficient ell',L,mp.nstr(Z42,18))

# Stable ordinary theta constants using short-time modular relation.
def theta_prod(L):
    if L<1:
        q=np.exp(-np.pi/L); n=np.arange(1,24,dtype=float)
        th4=1+2*np.sum((-1.)**n * q**(n*n)); th3=1+2*np.sum(q**(n*n))
        return (th4*th3)**4/L**4
    q=np.exp(-np.pi*L); n=np.arange(1,24,dtype=float)
    th2=2*np.exp(-np.pi*L/4)*np.sum(np.exp(-np.pi*L*((n-1)*n)))
    th3=1+2*np.sum(q**(n*n))
    return (th2*th3)**4

def integrand(L,h):
    return 4*np.pi**6*L**5*theta_prod(L)*np.exp(-2*np.pi*L*h)

def C(h): return quad(lambda L:integrand(L,h),0,100,epsabs=1e-8,epsrel=1e-11,points=[1.])[0]

N=np.arange(1,40001,dtype=float)
# subtract the exact h=0 value to accelerate tail (residual O(N^-3))
C0=8*np.pi**6*float(zeta(3,1)); Cp0=-1016*np.pi**4*float(zeta(7,1))
for h in [0,.08,.3,1.2,4.0]:
    series=C0+120*np.sum((zeta(6,.5+h/N)-zeta(6,.5))/N**3)
    val=C(h)
    print('h=',h,'C_4,2=',val,'series=',series)
    assert abs(series/val-1)<1e-9
# derivative and large h limit using independent quadrature
D1=quad(lambda L:-2*np.pi*L*integrand(L,0),0,100,epsrel=1e-11,points=[1.])[0]
assert abs(D1/Cp0-1)<1e-11
for h in [4.,16.,64.]:
    # rescale proper time by h to avoid adaptive quadrature missing narrow region
    y=quad(lambda s: integrand(s/h,h)/h,0,100,epsrel=1e-10,points=[1.])[0]
    ratio=y*h*h/np.pi**4
    print('h=',h,'C(h)h²/π⁴=',ratio)
    if h>=16: assert abs(ratio-1)<1e-5

def compact_hsum(L,rho):
    a=2*L*rho*rho
    if a<1:
        n=np.arange(1,18,dtype=float)
        return (1+2*np.sum(np.exp(-np.pi*n*n/a)))/np.sqrt(a)
    n=np.arange(1,18,dtype=float)
    return 1+2*np.sum(np.exp(-np.pi*a*n*n))
Rho0=945*np.sqrt(2)*np.pi*float(zeta(2.5,1))*(1-2**(-5.5))*float(zeta(5.5,1))
for rho in [0.8,0.4,0.2,0.1,.05,2.,8.,16.]:
    val=quad(lambda L:integrand(L,0)*compact_hsum(L,rho),0,100,epsrel=1e-11,points=[1.])[0]
    print('rho=',rho,'C_compact=',val,'rho C_compact / small-rho limit=',rho*val/Rho0,'rho^4(C_compact−C0)/(2*pi^4*zeta4)=',rho**4*(val-C0)/(2*np.pi**4*float(zeta(4,1))))
    if rho<=.1: assert abs(rho*val/Rho0-1)<1e-5
    if rho>=8: assert abs(rho**4*(val-C0)/(2*np.pi**4*float(zeta(4,1)))-1)<1e-5
# physical variables, b1=u+v b2=v-u, J=(atan b1-atan b2)/(2pi)
u,v,eps=s.symbols('u v eps',real=True)
JJ=(s.atan(eps*(v+u))-s.atan(eps*(v-u)))/(2*s.pi)
exp=s.series(JJ,eps,0,4).removeO().expand()
assert exp==eps*u/s.pi-eps**3*u**3/(3*s.pi)-eps**3*u*v*v/s.pi
print('physical angle map mixed cubic check and all D359 oscillator checks pass')
# Explicit first excited level and its generic-angle finite logarithmic primitive.
x0,y0=mp.mpf('.6'),mp.mpf('.4')
for ell in [2,3,4,5]:
    ell=mp.mpf(ell)
    J=x0/(2*mp.pi*ell); K=y0/(2*mp.pi*ell); q=mp.exp(-mp.pi*ell)
    rem=Z(J,K,ell)-2*(mp.cosh(x0)-1)
    first=8*q*mp.cosh(y0)*(mp.cosh(x0)-1)**2
    print('ell',ell,'first-excited coefficient ratio',mp.nstr(rem/first,12))
    assert abs(rem/first-1)<mp.mpf('.05')
for J,K,h in [(0.08,.11,.02),(.16,.18,.1),(.03,.0,.0)]:
    d=h+.5
    val=quad(lambda ell:8*np.exp(-2*np.pi*ell*d)*np.cosh(2*np.pi*ell*K)*(np.cosh(2*np.pi*ell*J)-1)**2/ell,0,100,epsabs=1e-11,epsrel=1e-11)[0]
    f=lambda a: np.log1p(-(a/d)**2)
    exact=-f(2*J+K)-f(2*J-K)-6*f(K)+4*f(J+K)+4*f(J-K)
    print('first excited logs J K h=',J,K,h,'value=',exact)
    assert abs(val-exact)<2e-10
# Equivariant spin characters: exact Clifford multiplicities, not assumptions on physical flux.
from itertools import product
x,y=s.symbols('x y', real=True)
weights=[1,-1,1,-1]
char=sum((-1)**sum(bits)*s.exp(x*sum(w*b for w,b in zip(weights,bits))) for bits in product([0,1],repeat=4))
assert s.simplify(char-((1-s.exp(x))*(1-s.exp(-x)))**2)==0
assert all(s.diff(char,x,n).subs(x,0)==0 for n in range(4))
assert s.diff(char,x,4).subs(x,0)==24
spectator=(s.exp(y)+s.exp(-y))
assert s.diff(char*spectator,x,4,y,2).subs({x:0,y:0})==48
print('First excited generic-angle threshold and long-multiplet index tests pass')
