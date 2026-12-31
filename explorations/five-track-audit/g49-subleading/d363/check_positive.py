"""Independent kernel normalisation and optimal event Fourier bound."""
from fractions import Fraction as F
import math

import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_legendre, roots_legendre, spherical_jn

a = math.exp(-1)
assert (1+a)/(1-a) < 3 and 1+((1+a)/(1-a))**2 < 6
# P(m)=m²+5m+7, and 32 P(m)-P(m+1) has positive coefficients.
assert 13 < 32 and all(c > 0 for c in (31, 32*5-7, 32*7-13))
D = 9*32**2
delta = F(1, 100*D)
for n in [3, 5]:
    assert n*(n+1)*delta + (1-D*delta)**(-n) - 1 < F(52, 1000)

# Fourier inversion for uniform unit mass on a k-shell: its transform is sinc(k |d|).
# Use the full chord interval to check all Jacobians independently of the support.
z, w = roots_legendre(384)
for d in [.2, float(delta)]:
    R = 1/(2*math.sqrt(d))
    r = (1-z)/(2*d)
    for l in [0, 1, 4, 18, 63]:
        for kR in [1.5, 8., 74.]:
            shell = np.sinc((kR/R)*np.sqrt(r)/np.pi)
            direct = np.dot(w, shell*eval_legendre(l, z))/(2*d)
            inverse = spherical_jn(l,kR)**2/d
            assert abs(d*(direct-inverse)) < 2e-12

# Exact integrals in each bin. Optimise p in [0,1], imposing only the average.
# The endpoints of the optimal arcs fall on bin boundaries for these choices.
N = 1680
x = np.arange(N+1)/N
for k in [1, -3, 7]:
    phases = 2*np.pi*k*x
    c = np.diff(np.sin(phases))/(2*np.pi*k)
    for mean in [.1,.25,.5,.75,.9]:
        assert abs(mean*N/(2*k)-round(mean*N/(2*k))) < 1e-8
        ans = linprog(-c, A_eq=np.ones((1,N)), b_eq=[N*mean], bounds=(0,1))
        assert ans.success
        assert abs(-ans.fun-np.sin(np.pi*mean)/np.pi) < 1e-10
# Zero first harmonic does not imply uniform marginal.
assert abs(np.mean(np.exp(2j*np.pi*np.array([0,.5])))) < 1e-15
assert .5 > 1/np.pi
print("PASS crossed uniform constants, shell Jacobian, charged event optimisation")
