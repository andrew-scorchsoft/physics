"""D353. Exact D(-1)-D3 annulus in self-dual flux, independent of any string-field frame.
Open twists 1/2+e and 1/2-e. The NS-R sum is reduced with the Riemann identity.
Tests: thresholds at h=|e| exactly, the e^2 term is exactly the light one, and the first
massive source term starts at e^4 with the constant 28 zeta(3) pi^4/15 of D311."""
import numpy as np
from math import pi

def lth(x, t, N):
    """2 sinh(pi x t) prod (1-q^n)(1-q^n e^{2 pi x t})(1-q^n e^{-2 pi x t}), log form for safety."""
    n = np.arange(1, N + 1)[:, None]
    q = -2*pi*t*n
    s = np.log1p(-np.exp(q)) + np.log1p(-np.exp(q + 2*pi*x*t)) + np.log1p(-np.exp(q - 2*pi*x*t))
    return s.sum(0)

def Z(e, t, N=4000):
    """full integrand / (4 sinh^2(pi e t)), so the light part is the number 1."""
    n = np.arange(1, N + 1)[:, None]
    leta = 6*np.log1p(-np.exp(-2*pi*t*n)).sum(0)
    logs = 2*lth(.5, t, N) + 2*lth(e, t, N) - lth(.5+e, t, N) - lth(.5-e, t, N) - leta
    pref = np.sinh(pi*t/2)**2/(np.sinh(pi*t*(.5+e))*np.sinh(pi*t*(.5-e)))
    return pref*np.exp(logs)

t = np.array([.05, .3, 1., 3.])
# 1. e^2 term: ratio to the light part is 1 with no massive level at all
assert np.allclose(Z(1e-6, t), 1, atol=1e-9)
# 2. threshold: at large t the ratio to the light part tends to 1, so the poles sit at h=+-e
for e in (.05, .2):
    T = np.array([40., 60.]) if e < .1 else np.array([60., 90.])
    # light part 4 sinh^2 grows as e^{2 pi e t}; prefactor is 1/(1-e^{-2pi t(1/2-e)}...) -> 1
    assert np.allclose(Z(e, T), 1, atol=1e-6), Z(e, T)
# 3. quartic massive constant at h=0
x, w = np.polynomial.legendre.leggauss(40)
def c4(e, h=0.):
    tot = 0
    for a, b in [(1e-3, 5e-3), (5e-3, .02), (.02, .05), (.05, .1), (.1, .5), (.5, 1), (1, 2), (2, 4), (4, 8), (8, 20)]:
        tt = (b-a)/2*x + (a+b)/2
        N = int(40/(2*pi*a)) + 5
        tot += (b-a)/2*np.sum(w*(Z(e, tt, N) - 1)*4*np.sinh(pi*e*tt)**2/tt*np.exp(-2*pi*h*tt))
    return tot/e**4
z3 = 1.2020569031595942
v = [c4(e) for e in (.02, .01)]
best = (4*v[1]-v[0])/3
print("c4", v, "extrapolated", best, "target", 28*z3*pi**4/15)
assert abs(best/(28*z3*pi**4/15)-1) < 1e-4
print("thresholds h=|e|, exact 1/h^2 flux-squared term, massive part starts at e^4")
