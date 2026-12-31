"""Checks for the two-bank entire-remainder argument."""
import cmath
from math import pi
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_legendre, beta
import sympy as sp

# Reflected energy bank, z=-Ru. Direct integral vs physical v first.
def bump(x):
    return ((x-1)*(2-x))**6/beta(7,7) if 1<x<2 else 0.

r,w = np.polynomial.legendre.leggauss(76)
r=(r+3)/2
w=w/2
for R in [10.,45.,280.]:
    for J in [0,6,19]:
        def amp(v,a):
            return eval_legendre(J,1-2*a/v)*np.cos(np.sqrt(v))
        direct = sum(wa*bump(a)*(w @ (np.array([bump(u) for u in r])*amp(R*r+a,a)))
                     for a,wa in zip(r,w))
        def crossed(v):
            return sum(wa*bump(a)*bump((v-a)/R)*amp(v,a)/R for a,wa in zip(r,w))
        other=quad(crossed, R+1, 2*R+2, points=[R+2,2*R+1],epsabs=1e-11)[0]
        assert abs(direct-other)<1e-9
# Semicircle harmonic measure by Poisson integral on the disk with odd reflection.
for z in [.1j, .22+.65j, -.31+.4j]:
    for R in [1., 20., 100.]:
        hm = (2/pi)*cmath.log((R+z)/(R-z)).imag
        def poisson(t):
            return (R**2-abs(z)**2)/abs(R*cmath.exp(1j*t)-z)**2
        avg = quad(lambda t:(poisson(t)-poisson(-t))/(2*pi),0,pi)[0]
        assert abs(avg-hm)<1e-12
s,t=sp.symbols('s t')
v=(s,t,-s-t)
assert sp.expand(sum(a**4 for a in v)/4-sum(a**2 for a in v)**2/8)==0
assert sp.series((1-sp.cos(s))**2,s,0,6).removeO()==s**4/4
print('Both banks, 9 harmonic measures and bounded real entire countercontrol pass')
