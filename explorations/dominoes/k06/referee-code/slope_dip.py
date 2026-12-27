"""Referee: attack the slope bound, the dip bound and the hilltop bound with random potentials, including varying noise.
Rates from a finite-volume (Scharfetter-Gummel) generator, symmetrised, which is a different discretisation from the authors'."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import hyp1f1
from scipy.optimize import brentq
rng = np.random.default_rng(12)
def rate(s, S, h):
    """generator g -> S^2/2 g'' + s g' on cell centres; weight rho/S^2 with rho = exp(2 int s/S^2); absorbing ends."""
    a = 2*s/S**2; F = np.concatenate([[0], np.cumsum((a[1:] + a[:-1])/2*h)])     # ln rho at centres
    e = np.diff(F)/2                                                       # edge: sqrt(rho rho) = rho_i e^{e}
    D = S*S/2/h**2; n = len(s)
    up = np.zeros(n); dn = np.zeros(n)
    up[:-1] = D[:-1]*np.exp(e); dn[1:] = D[1:]*np.exp(-e); up[-1] = D[-1]*np.exp(a[-1]*h/2); dn[0] = D[0]*np.exp(-a[0]*h/2)
    return eigh_tridiagonal(up + dn, -np.sqrt(up[:-1]*dn[1:]), select='i', select_range=(0, 0))[0][0]
assert abs(rate(np.full(4000, 2.), np.ones(4000), .005) - (2 + np.pi**2/2/400)) < 1e-3
h = .004; x = np.arange(-8, 8, h)
w = [9, 0]; wd = 0; nd = 0; wide = 0; wS = 0
for t in range(1200):
    s = np.zeros_like(x) + rng.uniform(0, 6)
    for _ in range(rng.integers(1, 5)):
        s += rng.normal()*8*np.exp(-(x - rng.uniform(-6, 6))**2/2/10**rng.uniform(-1.5, .8)**1)
    S = np.ones_like(x) if t % 2 else np.exp(rng.normal()*.4*np.tanh((x - rng.uniform(-4, 4))/10**rng.uniform(-1, .5)))
    # slope bound
    p = s - s.min() + rng.uniform(.3, 5); l = rate(p, S, h); lb = max(np.min(k*p - k*k*S*S/2) for k in np.linspace(.2, 3, 60)*p.min()/S.max()**2)
    w = min(w, [l/lb, t]) if lb > 0 else w
    # dip bound: s<0 on exactly (minimum, maximum), s>0 for a distance l below it
    z = np.where(s[:-1]*s[1:] < 0)[0]
    for a, b in zip(z[:-1], z[1:]):
        if s[a] > 0 and s[b] < 0:
            n = b - a
            if a - n < 0 or (s[a-n:a] < 0).any() or n < 5: continue
            nd += 1; Lr = rate(s, S, h); bd = np.pi**2*S[a-n:b+1].max()**2/8/(n*h)**2; wd = max(wd, Lr/bd)
            if Lr > 3 and t % 2: wide = max(wide, n*h)
print(f"slope bound: smallest rate/bound {w[0]:.4f}; dip bound: {nd} dips, largest rate/bound {wd:.4f}; widest non-eternal dip {wide:.3f} sigma")
# Is pi^2/8l^2 the best constant? steep fall above the minimum, flat between, steep fall after the maximum
for A in (10, 100, 1000):
    l = .6; hh = .0005; X = np.arange(-l - .05, l + .05, hh); s = np.where(X < 0, A, np.where(X < l, -1e-6, A)); print(f"  walls {A}: rate*8l^2/pi^2 = {rate(s*1., np.ones_like(X), hh)*8*l*l/np.pi**2:.3f}")
def hill(eta, R):
    f = lambda g: hyp1f1(g, .5, -eta*R*R); g = 1e-4
    while f(g) > 0: g *= 1.03
    return 2*eta*brentq(f, 1e-9, g)
print("hill: eta for rate 3 at R=1, 1.5, 3:", [round(brentq(lambda e: hill(e, R) - 3, .01, 3.3), 3) for R in (1, 1.5, 3)])
for eta, R in ((2.662, 1.), (2., 2.)):
    X = np.arange(-R, R, .001) + .0005; print("  finite volume against 1F1:", rate(eta*X, np.ones_like(X), .001), hill(eta, R))
