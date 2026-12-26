"""Decisive checks for T05-01. Needs only mpmath and numpy. Takes well under a minute.

Every line marked CERTIFIED uses interval arithmetic: the true value lies inside the printed bracket.
"""
import os
import sys
from fractions import Fraction as Q

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import boxes as bx

mp.mp.dps = 60
iv = mp.iv
iv.dps = 60
fails = []


def check(name, ok, extra=""):
    print(("PASS " if ok else "FAIL ") + name + ("  " + extra if extra else ""))
    if not ok:
        fails.append(name)


def show(I):
    return f"[{mp.nstr(mp.mpf(I.a), 9)}, {mp.nstr(mp.mpf(I.b), 9)}]"


# 1. The block formula: d^6 f / dx^2 dy^2 dz^2 = 1/r, and two known energies.
def sixth_difference(x, y, z, h):
    s = mp.mpf(0)
    for i, a in ((-1, 1), (0, -2), (1, 1)):
        for j, b in ((-1, 1), (0, -2), (1, 1)):
            for k, c in ((-1, 1), (0, -2), (1, 1)):
                s += a * b * c * bx.f(mp.mp, x + i * h, y + j * h, z + k * h)
    return s / bx.num(mp.mp, h) ** 6


v = sixth_difference(Q(3, 10), Q(7, 10), Q(11, 10), Q(1, 10**6)) * mp.sqrt(Q(179, 100).numerator / mp.mpf(100))
check("block formula differentiates to 1/r", abs(v - 1) < 1e-9, mp.nstr(v, 14))
cube = ((Q(1),) * 3, (Q(0),) * 3)
v = bx.energy(mp.mp, cube, cube)
check("self-energy of the unit cube is 1.88231264...", abs(v - mp.mpf("1.8823126443897")) < 1e-12, mp.nstr(v, 14))

# 2. Published results reproduced: Trillo and Navascues, critical distances 0.850872 and 2.21093.
g = lambda z: mp.erf(z / 2) / z
d1 = mp.findroot(lambda d: 1 / (12 * mp.sqrt(mp.pi)) - abs(mp.diff(g, d, 2)) / mp.sqrt(2), 0.85)
d2 = mp.findroot(lambda d: 1 / mp.sqrt(mp.pi) - mp.sqrt(2) * g(d), 2.2)
check("critical distances of arXiv 2411.02287", abs(d1 - 0.850872) < 1e-5 and abs(d2 - 2.21093) < 1e-5,
      f"{mp.nstr(d1, 7)}, {mp.nstr(d2, 7)}")

# 3. Certified values of G = E/|X|. Below sqrt(2) the pair must entangle.
root2 = iv.sqrt(iv.mpf(2))
E, X, G = bx.sideways_plates(iv)
check("CERTIFIED square plates, side 2, thickness 0.1, gap 0.1, shifted sideways by 1: G < sqrt2", G.b < root2.a, show(G))
G_plate, X_plate = G, X
E, X, G = bx.sideways_plates(iv, t=Q(2))
check("CERTIFIED control, cubes of side 2, gap 0.1, same shift: G > sqrt2", G.a > root2.b, show(G))

N = 8
sides = [Q(int(round(2000 * (1 - i / N) ** 0.5)), 1000) for i in range(N)]
E, X, G = bx.facing_spires(iv, sides, Q(5), Q(1, 50), Q(1, 50))
check("CERTIFIED spire and flipped spire, wide ends facing, shifted ALONG the line by 0.02, gap 0.02: G < sqrt2",
      G.b < root2.a, show(G))
G_spire = G
# control: the same two spires, not flipped (wide end facing a narrow tip). The published theorem says G >= 2.
w = bx.spire_layers(sides, Q(5), Q(1, 50))
D = Q(5) * N + Q(2, 50)
m = [(q, (s, (c[0], c[1], c[2] + D))) for q, (s, c) in w]
E, X = bx.pair(iv, w, w), abs(bx.pair(iv, w, m))
check("CERTIFIED control, both spires the same way up: G >= 2 as published", E.a / X.b >= 2, show(E / X))


# 4. The partial transpose itself, built from the master equation, not from the ratio.
def partial_transpose_min(E1, E2, X, tau, product_state=None):
    """rho_{s,s'} evolves by exp(-tau |mu_s - mu_s'|^2 + i tau (V_s - V_s')) with mu_s = (s1 w1 + s2 w2)/2."""
    S = [(a, b) for a in (1, -1) for b in (1, -1)]
    psi = np.full(4, 0.5) if product_state is None else product_state
    rho = np.zeros((4, 4), complex)
    for i, s in enumerate(S):
        for j, r in enumerate(S):
            u, v = (s[0] - r[0]) / 2, (s[1] - r[1]) / 2
            decay = u * u * E1 + v * v * E2 + 2 * u * v * X
            phase = X / 2 * (s[0] * s[1] - r[0] * r[1])
            rho[i, j] = psi[i] * np.conj(psi[j]) * np.exp(tau * (-decay + 1j * phase))
    assert np.linalg.eigvalsh(rho).min() > -1e-12
    pt = rho.reshape(2, 2, 2, 2).transpose(2, 1, 0, 3).reshape(4, 4)
    return np.linalg.eigvalsh(pt).min()


def closed_form(G, x):
    e = iv.exp(-G * x)
    ch, sh = (iv.exp(x) + iv.exp(-x)) / 2, (iv.exp(x) - iv.exp(-x)) / 2
    return (1 - e * ch - iv.sqrt(e * e * sh * sh + 4 * e * iv.sin(x / 2) ** 2)) / 4


for name, G, x in (("plates", G_plate, "0.45"), ("spires", G_spire, "0.55")):
    lam = closed_form(G, iv.mpf(x))
    direct = partial_transpose_min(float(G.mid), float(G.mid), 1.0, float(x) / 2)
    check(f"CERTIFIED {name}: partial transpose has a negative eigenvalue at x={x}", lam.b < 0, show(lam))
    check(f"  and the 4 by 4 density matrix agrees", abs(direct - float(lam.mid)) < 1e-12, f"{direct:.9f}")
rng = np.random.default_rng(1)
worst = 1.0
for _ in range(4000):   # control: E1 E2 >= 2 X^2 must never entangle, for any product state or time
    E1 = np.exp(rng.normal()); X = 1.0; E2 = 2 * X * X / E1 * (1 + 0.2 * rng.random())
    a, b = (rng.normal(size=2) + 1j * rng.normal(size=2) for _ in "ab")
    psi = np.kron(a / np.linalg.norm(a), b / np.linalg.norm(b))
    worst = min(worst, partial_transpose_min(E1, E2, X * rng.choice([1, -1]), 10 ** rng.uniform(-3, 1), psi))
check("control: 4000 random states with E1 E2 >= 2 X^2 never entangle", worst > -1e-12, f"{worst:.2e}")

# 5. The repair theorem: random mirror-symmetric layered bodies with angle <= 72 degrees.
def mode_ratio(q, phi, a, z, h, z2, h2, gap):
    """One lateral wave. Body = layers of complex weight h at heights z; the body is moved by a with phase phi."""
    def diff(z, h):
        return (np.concatenate([z - a / 2, z + a / 2]),
                np.concatenate([h * np.exp(-1j * phi / 2), -h * np.exp(1j * phi / 2)]))
    (u, w), (v, y) = diff(z, h), diff(z2, h2)
    v = v - v.min() + u.max() + gap
    K = lambda p, r: np.exp(-q * abs(p[:, None] - r[None, :]))
    e1, e2 = (w.conj() @ K(u, u) @ w).real, (y.conj() @ K(v, v) @ y).real
    return np.sqrt(e1 * e2) / max(abs(w.conj() @ K(u, v) @ y), 1e-300)


def body(rng, L, mirror=True):
    n = rng.integers(1, 5)
    z, h = rng.uniform(-L / 2, L / 2, n), rng.normal(size=n) + 1j * rng.normal(size=n)
    return (np.concatenate([z, -z]), np.concatenate([h, h])) if mirror else (z, h)


low, low_steep = 9.0, 9.0
for i in range(40000):
    a, L = 10 ** rng.uniform(-2, 0.5), 10 ** rng.uniform(-3, 0.7)
    phi = a * 3.09 * rng.uniform(-1, 1)     # tan(72 degrees) = 3.0777
    gap = rng.choice([0, 0.05])
    low = min(low, mode_ratio(1.0, phi, a, *body(rng, L), *body(rng, L), gap))
    if i % 4 == 0:
        low_steep = min(low_steep, mode_ratio(1.0, a * 8 * rng.uniform(-1, 1), a, *body(rng, L), *body(rng, L), gap))
check("random mirror-symmetric bodies within 72 degrees: G >= sqrt2", low > 2**0.5, f"smallest {low:.4f}")
check("control: the same search does find G < sqrt2 when steeper angles are allowed", low_steep < 2**0.5, f"smallest {low_steep:.4f}")
n, a = 80, 0.25             # planted failure: a stack that fades away slowly, facing its own mirror image
z, h = -a * np.arange(n), 1 - np.arange(n) / n + 0j
r = mode_ratio(1.0, 0.0, a, z, h, -z, h, 0.05)
r2 = mode_ratio(1.0, 0.0, a, z, h, z, h, 0.05)
check("control: a fading stack facing its mirror image breaks the bound, the same way up it does not",
      r < 2**0.5 and r2 >= 2, f"{r:.4f}, {r2:.4f}")

# 6. Angle 72 degrees (tan < 3.09): cos(3.09 s) > y(s) on [0.45, 0.8815], by interval subdivision. See PROOF.md.
n, ok = 4000, True
for i in range(n):
    s = iv.mpf([mp.mpf("0.4499"), mp.mpf("0.4501")]) + iv.mpf([i, i + 1]) * iv.mpf("0.4316") / n
    e = iv.exp(-s)
    y = (root2 + 1) * (root2 * (1 + e * e) - 2) / (2 * e)
    ok &= (iv.cos(iv.mpf(309) / 100 * s) - y).a > 0
check("CERTIFIED angle bound used in the repair theorem", bool(ok))

print("\nALL CHECKS PASSED" if not fails else f"\nFAILED: {fails}")
sys.exit(1 if fails else 0)
