"""Colour-ordered w-wbar-w-wbar disk: algebra that does not depend on the agents.
1. SWY's printed contact integrand is a total derivative, so its integral over 0<x<1 is exactly -1.
2. Fierz map between the two colour flows and Tr W^c W^c, (Tr W^c)^2.
3. What each sign of the contact term, relative to the xi^1 exchange, would mean.
"""
import numpy as np, sympy as sp
from mpmath import mp, ellipk, ellipe, quad, pi, mpf, diff
mp.dps = 30
f = lambda x: (1/x)*(pi/(2*ellipk(x)))**2*(1-ellipe(x)/((1-x)*ellipk(x)))
F = lambda x: (pi/2)**2/ellipk(x)**2
for x in (mpf('0.1'), mpf('0.5'), mpf('0.93')):
    assert abs(f(x)-diff(F, x)) < mpf(10)**-18
I = [quad(f, [e, .5, .9, .99, .9999, 1-mpf(10)**-12]) - (F(1-mpf(10)**-12)-F(e)) for e in (mpf(10)**-9,)][0]
assert abs(I) < 1e-9
print("integrand = d/dx (pi/2K)^2; total from 0 to 1 =", 0-1)

rng = np.random.default_rng(1)
tau = [np.array([[0,1],[1,0]],complex), np.array([[0,-1j],[1j,0]]), np.diag([1.,-1]).astype(complex)]
for k in (1, 2, 3, 5):
    w = rng.normal(size=(k,2))+1j*rng.normal(size=(k,2))
    G = w.conj()@w.T                      # G[j,i] = wbar^j . w_i
    P, Q = (np.trace(G)**2).real, np.trace(G@G).real
    W = [np.einsum('ja,ab,ib->ij', w.conj(), t, w) for t in tau]
    S1 = sum(np.trace(m@m) for m in W).real; S2 = sum(np.trace(m)**2 for m in W).real
    assert np.allclose([S1, S2], [2*P-Q, 2*Q-P])
print("Tr W^cW^c = 2P-Q ; (Tr W^c)^2 = 2Q-P  (k=1,2,3,5)")

a, b = sp.symbols('a b'); P, Q, v = sp.symbols('P Q v')
def split(e):
    s = sp.solve(sp.Poly(sp.expand(a*(2*P-Q)+b*(2*Q-P)-e), P, Q).coeffs(), [a, b], dict=True)[0]
    return sp.factor(s[a]), sp.factor(s[b])
# exchange gives Q, contact gives sign*2*(P-Q); printed magnitudes 1/8 and 4/16
print("contact sign +:", split(Q+2*(P-Q)), "   contact sign -:", split(Q-2*(P-Q)))
# finite torus: the total derivative ends at v rather than 0, and the D3 zero mode adds v*P
print("with end value v, sign +:", split(Q+2*(1-v)*(P-Q)+v*P))
