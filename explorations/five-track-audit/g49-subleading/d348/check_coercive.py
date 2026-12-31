#!/usr/bin/env python3
"""Test the worst inverse-radius charged cubic and its uniform remainder."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_genlaguerre, gamma
# Pure cubic V=ρh²: t*Z²/r. Exact square moment exists for n=0, but cube does not.
# For real positive t, 0 <= exp(-u)-1+u <= u²/2. Test directly at the moments.
# Outer r integral uses adaptive quadrature, inner Z uses Gauss-Laguerre.
for n in range(3):
    z,w=roots_genlaguerre(160,2)
    w=w/2
    norm=2/gamma(n+1.5)
    bound=180/(n+0.5)
    def sat(t,r):
        u=t*z*z/r
        return float(np.dot(w,np.expm1(-u)+u))
    for t in [0.01,0.003,0.001,0.0003]:
        mag=quad(lambda r:norm*r**(2+2*n)*math.exp(-r*r)*sat(t,r),0,12,epsabs=1e-11,epsrel=2e-7,limit=250)[0]
        assert 0<=mag<=bound*t*t*(1+1e-7),(n,t,mag,bound*t*t)
        print(f'n={n} t={t:g} remainder/t²={mag/t**2:.8g} bound={bound:.8g}')
# The leading h-cut loss with weight 1 is bounded by ∫r² over r<t Z/δ.
# Linear worst r^-1 insertion is bounded by t ∫r dr over same interval.
# These exact source-zero estimates agree in power and constants with exchanged integral.
for t in [0.02,0.01,0.005]:
    delta=0.2
    for power in [0,-1]:
        from scipy.special import gammaincc
        p=2+power
        val=quad(lambda r:r**p*math.exp(-r*r)*gammaincc(3,delta*r/t),0,12,epsabs=1e-13)[0]
        bd=(t/delta)**(p+1)*gamma(p+4)/(2*(p+1))
        assert 0<val<=bd
print('Charged cubic O(t²) and complementary Taylor-tail bounds passed.')
