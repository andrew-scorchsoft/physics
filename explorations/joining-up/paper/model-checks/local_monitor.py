"""Miki, Li, Ma, Liu and Chen (arXiv:2611.17642), "Regime II": each body is watched by its own
device, whose reading error z and back-action force f may be correlated. Is it a way round us?

Two bodies A, B. The record of each pushes both. Noise forces (paper's S, hbar = 1, [z,f] = i gives
Szz Sff - Szf^2 >= 1):
    F_A = f_A + Ks z_A + K z_B ,   F_B = f_B + Ks z_B + K z_A .
Ks is a body's pull on itself, K the pull between them.
"""
import numpy as np
from scipy.optimize import minimize
K, Ks = 0.7, 1.3


def S(v):
    """v = (log Szz, Szf/..., excess) for each device; returns the 2x2 force noise"""
    q = []
    for lz, c, ex in (v[:3], v[3:]):
        z = np.exp(lz); f = (1 + c * c) / z + ex * ex     # Szz Sff - Szf^2 = 1 + excess
        q.append((z, f, c))
    (za, fa, ca), (zb, fb, cb) = q
    AA = fa + 2 * Ks * ca + Ks**2 * za + K**2 * zb
    BB = fb + 2 * Ks * cb + Ks**2 * zb + K**2 * za
    AB = K * (ca + Ks * za) + K * (cb + Ks * zb)
    return AA, BB, AB


rng = np.random.default_rng(2)
best = lambda fun: min(minimize(fun, rng.normal(size=6) * 1.5, method="Nelder-Mead",
                       options=dict(maxiter=20000, maxfev=20000, xatol=1e-10, fatol=1e-12)).fun for _ in range(40))

print("1. One body on its own (K = 0). Uncorrelated device: least noise 2 Ks =", 2 * Ks)
print("   Correlated device: choose Szf = -Ks Szz, then the noise is 1/Szz:",
      [float(round((1 + (Ks * z)**2) / z - 2 * Ks * Ks * z + Ks**2 * z, 6)) for z in (1, 1e2, 1e4)])
print("   So a record's noise CAN be cancelled if other noise is tied to it.")
print("   That is why the glow theorem has to assume that other noise is independent.")
print("\n2. Two bodies. Least value of det S / (4 K^2):", best(lambda v: (lambda a, b, c: (a * b - c * c) / (4 * K * K))(*S(v))))
print("   Least value of max(S_AA, S_BB) / (2 K):     ", best(lambda v: max(S(v)[:2]) / (2 * K)))
print("   A quiet A needs a loud B: least S_BB given S_AA (S_AA S_BB / 4K^2 >= 1):")
for target in (1e-1, 1e-2):
    r = best(lambda v: S(v)[1] + 1e6 * max(0, S(v)[0] / target - 1)**2)
    print(f"   S_AA <= {target}:  S_BB >= {r:.4f}   (4K^2/S_AA = {4*K*K/target:.4f})")
print("\nThe trick darkens one body, never both. The no-entangling theorem makes no independence")
print("assumption, so it still covers this. The paper itself treats massive bodies, not fields.")
