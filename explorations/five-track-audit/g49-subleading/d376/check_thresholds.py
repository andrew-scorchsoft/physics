#!/usr/bin/env python3
"""D376 independent massless phase/cutoff arithmetic; no full string coefficient."""
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1
from math import pi,log,exp
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=45
# Dimensionful mixed phase space and transverse pole moments
for s in (.3,1.,5.):
    for j,c in ((0,12288),(1,6144),(2,2048)):
        ans=quad(lambda k:k*(s-2*np.sqrt(s)*k)**(2-j)/(256*pi**4),0,np.sqrt(s)/2)[0]
        assert abs(ans*c*pi**4/s**(3-j)-1)<1e-10
# Phase equality with canonical λ=1/(2T3), κ²=π/T3²
T3=1.7;s=.6
assert abs((s**4/(4*T3*T3))/(16*pi) - pi*s**4/(64*pi*pi*T3*T3))<1e-16
# Exact O-prime: independent c,d integral after integrating d
for eps in (.15,.7,3.):
    a=quad(lambda c:log((c+eps)/eps)/c**2,eps,np.inf)[0]
    b=quad(lambda x:1/max(x,1-x),0,1,points=[.5])[0]/eps
    assert abs(a/(2*log(2)/eps)-1)<1e-9
    assert abs(b/a-1)<1e-9
    # independent radial bubble integral, using E1 and each line cutoff
    def ff(q):
        return quad(lambda x:exp1(eps*q*max(x,1-x)),0,1,points=[.5])[0]
    rad=quad(ff,0,np.inf)[0]
    assert abs(rad/a-1)<1e-8
    print('eps',eps,'Oprime',-rad/(2*(4*pi)**4))
# Check pointwise remainder bound and scaling after matched O(0) subtraction
def remainder(t):
    if t<1e-4:return t*t/3-t**3/4+t**4/5
    return np.log1p(t)/t-1+t/2
for t in np.logspace(-8,8,100):
    z=remainder(t)
    assert 0<=z<=min(t/2,t*t/3)*(1+1e-11)
for S in (1e-2,1e-3,1e-4):
    v=quad(lambda q:q*quad(lambda x:exp1(q*max(x,1-x)),0,1,points=[.5])[0]*remainder(S/q),0,np.inf,epsabs=1e-10,limit=200)[0]
    assert 0<v/(S*S*(1+log(S)**2))<3
    print('S',S,'remainder / S²(1+log² S)',v/(S*S*(1+log(S)**2)))
# E1 series and closed propagator recurrence, two independent integrals
for L in (mp.mpf('.3'),mp.mpf('2')):
    S=mp.mpf('1e-5')
    x=L*S
    B=mp.quad(lambda z:mp.e1(x*max(z,1-z)),[0,.5,1])
    Bapprox=-mp.log(x)-mp.euler-mp.log(2)+1+3*x/4
    assert abs(B-Bapprox)<x*x
    I=mp.quad(lambda ell:mp.exp(-S*ell)/ell**3,[L,1/S,mp.inf])
    exact=mp.exp(-x)/(2*L*L)-S*mp.exp(-x)/(2*L)+S*S*mp.e1(x)/2
    approx=1/(2*L*L)-S/L+S*S*(mp.mpf(3)/4-mp.euler/2-mp.log(x)/2)+L*S**3/6
    assert abs(I-exact)<mp.mpf('1e-40')
    assert abs(I-approx)<L*L*S**4
    assert abs((I-1/(2*L*L)+S/L-S*S*(mp.mpf(3)/4-mp.euler/2-mp.log(x)/2))/(L*S**3)-mp.mpf(1)/6)<x
# λ³ × H=4K × sum of cubes =3stu
assert F(4**3*4*3,4**4)==3
print('PASS canonical cuts, mixed poles, common cutoff Oprime, finite IR remainder, open/closed collar expansions')
