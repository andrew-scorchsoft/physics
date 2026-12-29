"""Referee checks for A-DRESS.md (N-REFEREE.md). One thread, a few seconds.

1. Tails P=k (1/r in space) with E=sqrt(k^2+m^2) on the zone: is [K,P]=iH exact?
   K_xy = (x+y)/2 E(x-y).  The defect [K,P]-iH is compared with -i E(pi) (-1)^(x-y).
2. Rotation closure: smallest rms miss of (P2 d1 - P1 d2)P = (P2,-P1) for finite reach.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import least_squares

# ---- 1
m = 0.5
M = 1 << 17
k = (np.arange(M) + 0.5) * 2 * np.pi / M - np.pi
E = np.sqrt(k**2 + m**2)
N = 40000                       # truncation of the internal sum


def four(f, r):
    return np.sum(f * np.exp(1j * k * r)) / M


r = np.arange(-N, N + 1)
half = np.exp(-1j * np.pi * r) * np.exp(1j * np.pi * r / M)
spec = np.fft.ifft(E)
Er = (half * spec[r % M]).real
Pr = np.where(r == 0, 0, 1j * -(-1.0) ** r / np.where(r == 0, 1, r))   # int k e^{ikr}
assert abs(Pr[N + 3] - four(k, 3)) < 1e-6 and abs(Er[N + 3] - four(E, 3)) < 1e-9
print("1. defect of [K,P]-iH with P=k, against -i E(pi)(-1)^d")
for d in (0, 1, 2, 5, 20, 100):
    # x=d, y=0, sum over z
    z = np.arange(-N // 2, N // 2)
    Ez, Pz = Er[d - z + N], Pr[z + N]
    P2, E2 = Pr[d - z + N], Er[z + N]
    c = np.sum((d + z) / 2 * Ez * Pz) - np.sum(P2 * (z / 2) * E2)
    D = c - 1j * Er[d + N]
    print(f"   d={d:4d}  defect={D:.4f}  expected={-1j*np.sqrt(np.pi**2+m**2)*(-1)**d:.4f}")

# ---- 2
n = 24
q = np.arange(n) * 2 * np.pi / n
k1, k2 = np.meshgrid(q, q, indexing="ij")


def miss(c, R):
    """P1 = sum c_ab sin(a k1) cos(b k2), P2 its mirror; unit slope at k=0."""
    c = c.reshape(R, R + 1)
    P1 = d1 = d2 = 0
    a = np.arange(1, R + 1)
    c = c / np.sum(c * a[:, None])
    for i in range(R):
        for b in range(R + 1):
            A = i + 1
            P1 = P1 + c[i, b] * np.sin(A * k1) * np.cos(b * k2)
            d1 = d1 + c[i, b] * A * np.cos(A * k1) * np.cos(b * k2)
            d2 = d2 - c[i, b] * b * np.sin(A * k1) * np.sin(b * k2)
    P2 = P1.T
    e = (P2 * d1 - P1 * d2 - P2)
    return (e / np.sqrt(np.mean(P1**2 + P2**2))).ravel()


print("2. best rms miss of rotation closure, relative to rms |P|")
rng = np.random.default_rng(1)
for R in (1, 2, 3, 4):
    best = 9
    for t in range(6):
        c0 = np.zeros((R, R + 1)); c0[0, 0] = 1
        c0 = c0 + 0.3 * t / 5 * rng.normal(size=c0.shape)
        s = least_squares(lambda c: miss(c, R), c0.ravel(), max_nfev=200)
        best = min(best, np.sqrt(2 * s.cost) / n)
    print(f"   reach {R}: {best:.3f}")
