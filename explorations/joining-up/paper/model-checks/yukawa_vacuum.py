"""Does the classical-quantum Yukawa theory of Carney and Matsumura (arXiv:2412.04839) make
particles from the vacuum at a finite rate?  They compute two-body scattering, not this.

From eq. (14): decoherence D0/2 (Delta J)^2, and a classical field with diffusion D2 whose average
response is G(k) = 1/(k^2 + mphi^2) with k^2 = -s. J = lambda chi^2, and eq. (17): D0 D2 >= 1.
Integrating the classical field out, matter feels noise  N(s) = lambda^2 [D0 + D2 G(s)^2].
Pair rate per volume and time and per d^4P = N(s) rho(s), rho = sqrt(1-4m^2/s)/(8 pi) times a constant.
The bound below is ours. Units m = 1.
"""
import numpy as np
from scipy.integrate import quad

m, mphi, lam = 1.0, 0.1, 1.0
G = lambda s: 1 / (mphi**2 - s)
N = lambda s, D0, D2: lam**2 * (D0 + D2 * G(s)**2)
rho = lambda s: np.sqrt(1 - 4 * m * m / s) / (8 * np.pi)

print("1. Noise is never below the pull, whatever D0 is (D2 = 1/D0, the least allowed)")
for s in [4.5, 10, 100]:
    D = np.logspace(-8, 8, 160001)
    r = (N(s, D, 1 / D) / (lam**2 * abs(G(s)))).min()
    print(f"   s={s:6}  min over D0 of N/|F| = {r:.6f}")
    assert r > 1.999

print("\n2. Pairs made per volume and time with 4.5 < s < 10, total boost up to rapidity Y (D0=D2=1)")
band = quad(lambda s: N(s, 1, 1) * rho(s) * s / 2, 4.5, 10)[0]     # d^4P = ds s/2 sinh^2 y dy dOmega
prev = None
for Y in [1, 2, 4, 6, 8]:
    tot = band * 4 * np.pi * quad(lambda y: np.sinh(y)**2, 0, Y)[0]
    print(f"   Y={Y}  {tot:.4g}" + ("" if prev is None else f"   x{tot/prev:.1f}"))
    prev = tot
print("   It grows as exp(2Y): no finite total.")

print("\n3. The same by brute force in a boosted frame: count pairs in a momentum box |p1|,|p2| < L")
rng = np.random.default_rng(1)
for L in [5, 10, 20, 40]:
    n = 4_000_000
    p1, p2 = rng.uniform(-L, L, (2, n, 3))
    e1, e2 = np.sqrt(1 + (p1**2).sum(1)), np.sqrt(1 + (p2**2).sum(1))
    s = (e1 + e2)**2 - ((p1 + p2)**2).sum(1)
    w = np.where((s > 4.5) & (s < 10), N(s, 1, 1) / (4 * e1 * e2), 0)
    vol = (2 * L)**6 / (2 * np.pi)**6
    print(f"   L={L:3}  {w.mean()*vol:.4g} +- {w.std()/n**.5*vol:.1g}")
print("   It grows as L^2, as it must: exp(2Y) with L ~ exp(Y).")

print("\n4. A particle already there, at rest: total rate of being kicked, up to final momentum L")
for L in [10, 100, 1000]:
    t = quad(lambda p: 4*np.pi*p*p/(2*np.sqrt(p*p+1)) * (1 + 1/(2*np.sqrt(p*p+1)-2+mphi**2)**2), 0, L, limit=800, points=[.01,.1,1])[0]
    print(f"   L={L:5}  {t:.4g}")
print("   Each two-body scattering probability is finite and covariant, as the paper finds.")
print("   It's the sum over what else can happen that has no limit.")
