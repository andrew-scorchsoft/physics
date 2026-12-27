"""The best counterexample: gravity that acts only on particles that are already there.

Kicks use S_i, the part of T_i that scatters a particle (a^dagger a). It never makes or absorbs pairs.
1. The vacuum is untouched, the step can't entangle, and rates look the same at every speed.
2. The price: S isn't local. How far outside the light cone does it reach?
"""
import numpy as np
from scipy.special import k1
from scipy.integrate import quad
import field
from four_rates import pt, lowest, dag
rng = np.random.default_rng(4)
m = 1.0

print("1a. Small field, scattering part only, noise |F| each, F = 1/(1+|s|) at spacelike momenta")
N = field.O.shape[0]
same = np.isclose(field.en[:, None] == 0, field.en[None, :] == 0)           # drop vacuum <-> pair
field.O = field.O * same
T = [t for t in field.build(1.0, 0, 'real')]
vac = np.eye(N)[0]; w = np.kron(vac, vac)
print("    effect on the vacuum:", abs(field.L(T, np.outer(w, w).astype(complex))).max())
for lev in (1.0, .8):
    T = field.build(lev, 0, 'real'); lo = 0
    for _ in range(25):
        a, b = [(lambda z: z/np.linalg.norm(z))(rng.normal(size=N) + 1j*rng.normal(size=N)) for _ in 'ab']
        r = field.L(T, np.outer(np.kron(a, b), np.kron(a, b).conj()))
        lo = min(lo, lowest(pt(r, N, N), np.kron(a, b.conj())))
    print(f"    noise {lev} x least: lowest partial transpose, 25 random product inputs: {lo:+.4f}")

print("1b. Kick rate x energy for one particle, F = 1/(Q^2 (1+Q^2)^2), at three speeds (should agree)")
def rate(p):
    E = np.sqrt(m*m + p*p)
    def inner(k):                                                              # k = |p'|
        Ek = np.sqrt(m*m + k*k)
        # Q^2 = -2m^2 + 2 E Ek - 2 p k cos, from A - B to A + B; the integral over angle is exact
        A = -2*m*m + 2*E*Ek; B = 2*p*k
        if B < 1e-12: return k*k/Ek/(A*(1 + A)**2)
        g = lambda x: np.log(x/(1 + x)) + 1/(1 + x)                            # integral of 1/(x (1+x)^2)
        lo = max(A - B, 1e-15)
        return k*k/(2*Ek)*(g(A + B) - g(lo))/B
    pts = [p] if p > 0 else None
    a = quad(inner, 1e-9, p + 5, points=pts, limit=800)[0] + quad(inner, p + 5, p + 5000, limit=800)[0]
    return a*2*np.pi
print("   ", [round(rate(p), 4) for p in (0.0, 1.0, 5.0)])

print("2. Reach outside the light cone. The commutator of S(x) with S(0) is carried by the Wightman function")
W = lambda r: m*k1(m*r)/(4*np.pi**2*r)
print("    r in Compton lengths, size relative to r = 1, and exp(-(r-1)):")
for r in (1, 2, 5, 10, 20):
    print(f"    {r:4}  {W(r)/W(1):.2e}  {np.exp(-(r-1.)):.2e}")
print("    Compton length: electron 3.9e-13 m, proton 2.1e-16 m")
