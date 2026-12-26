"""Referee's second set of checks for T05-34, written after reading PROOF.md.

Run: python after_reading.py   (well under a minute; numpy, scipy, mpmath)
Signature (-,+,+,+); p^2 > 0 is spacelike. Nothing is imported from the author's script.
"""
import numpy as np
from scipy.integrate import quad, dblquad
from scipy.special import j1
rng = np.random.default_rng(7)
eta = np.diag([-1., 1, 1, 1])


def say(tag, ok, note=""):
    print(("ok    " if ok else "BROKE ") + tag + ("  " + note if note else "")); assert ok


# 1. Section 3 step 5: superpotential symmetries, conservation and reconstruction.
def conserved(p):
    pl = eta @ p; p2 = p @ pl
    th = np.eye(4) - np.outer(p, pl) / p2            # theta^mu_nu
    S = rng.normal(size=(4, 4)); S += S.T
    return th @ S @ th.T, pl, p2
p = np.array([.3, .5, -1.1, .9]); b, pl, p2 = conserved(p)
U = -(np.einsum('mn,a,b->manb', b, p, p) + np.einsum('ab,m,n->manb', b, p, p)
      - np.einsum('mb,n,a->manb', b, p, p) - np.einsum('an,m,b->manb', b, p, p)) / p2**2
back = -np.einsum('manb,a,b->mn', U, pl, pl)
say("superpotential: antisymmetric in (mu,alpha) and (nu,beta), rebuilds b",
    np.allclose(U, -U.transpose(1, 0, 2, 3)) and np.allclose(U, -U.transpose(0, 1, 3, 2)) and np.allclose(back, b))

# 2. The distribution-free trade-off s^2 <= 4(1-BC)(V+ + V- + s^2/2), on random mixtures.
x = np.linspace(-12, 12, 4001); dx = x[1] - x[0]; worst = 0
for _ in range(4000):
    def dens():
        q = sum(w * np.exp(-(x - c)**2 / (2 * s * s)) / s for w, c, s in
                zip(rng.random(3), rng.normal(0, 1.5, 3), .2 + rng.random(3)))
        return q / (q.sum() * dx)
    a, c = dens(), dens()
    ma, mc = (x * a).sum() * dx, (x * c).sum() * dx
    va, vc = ((x - ma)**2 * a).sum() * dx, ((x - mc)**2 * c).sum() * dx
    BC = np.sqrt(a * c).sum() * dx; s2 = (ma - mc)**2
    worst = max(worst, s2 / (4 * (1 - BC) * (va + vc + s2 / 2)))
say("non-Gaussian trade-off holds on 4000 random pairs", worst <= 1 + 1e-9, f"largest ratio {worst:.3f}")

# 3. p^4 Pi_2 is a polynomial, so it maps compact sources to compact, conserved, traceless ones.
#    This lets causality of G itself be used (see REFEREE.md, fix 3).
for kind in range(3):
    p = rng.normal(size=4); pl = eta @ p; p2 = p @ pl
    A = p2 * np.eye(4) - np.outer(p, pl); S = rng.normal(size=(4, 4)); S += S.T
    X = A @ S @ A.T; X = X - (p2 * eta - np.outer(p, p)) * np.trace(eta @ X) / (3 * p2) if abs(p2) > 1e-9 else X
    P = p2 * eta - np.outer(p, p); Al = p2 * eta - np.outer(pl, pl)
    Y = A @ S @ A.T - P * np.sum(Al * S) / 3              # no division: polynomial in p
    say(f"polynomial spin-2 operator, random p #{kind}", np.allclose(Y @ pl, 0) and
        abs(np.trace(eta @ Y)) < 1e-9 and np.allclose(X, Y))

# 4. ESCAPE the README does not list: infinite decoherence, zero noise, on spin-2 spacelike modes.
#    D(b) = +inf if the traceless part is non-zero, finite otherwise. That is positive and boost
#    invariant (the condition "traceless part is zero" is), and M*D is unbounded, so any G is allowed.
def boost(e, n=1):
    L = np.eye(4); L[0, 0] = L[n, n] = np.cosh(e); L[0, n] = L[n, 0] = np.sinh(e); return L
def Dinf(T):   # static p along z; components over (t,x,y)
    g = np.diag([-1., 1, 1, 0]); tr = np.trace(g @ T)
    TT = T - g * tr / 3
    return np.inf if np.abs(TT).max() > 1e-9 else tr**2
g3 = np.diag([-1., 1, 1, 0]); T1 = np.zeros((4, 4)); T1[0, 1] = T1[1, 0] = 1
vals = [(Dinf(boost(e) @ T @ boost(e).T)) for T in (T1, 2 * g3) for e in (0, .7, 2)]
say("infinite decoherence is a positive, boost-invariant escape", vals[:3] == [np.inf] * 3 and np.allclose(vals[3:], 36), str(vals))

# 5. Spinning ring with the Hirotani-Matsumura form, by brute 2-d integration of the vector current.
#    Exponent per unit time = (D0/2) int d^3k/(2pi)^3 [2 T.T - (2/3) tr^2], T_0i = J_i, sign -4|J|^2.
R, s = 1., .2
f = lambda kz, q: q * (2 * np.pi * R * j1(q * R))**2 * np.exp(-(q * q + kz * kz) * s * s)
I = 2 * dblquad(f, 0, 45, 0, 45, epsabs=1e-6)[0] / (2 * np.pi)**2
say("ring exponent agrees with verify.py", abs(-2 * I + 24.230) < 5e-3, f"{-2*I:.3f}")

# 6. LOG section 7 has no script. Slow limit: P/mass = (hbar G/pi) int k^2 f(k) dk, with N = |F|,
#    F = 4 pi G m^2 f/k^2 and P = int d^3k/(2pi)^3 (k^2/2m) N. The mass cancels.
fA = lambda u: ((1 + np.sqrt(1 + u * u)) / 2)**-12.
J = quad(lambda u: u * u * fA(u), 0, np.inf)[0]; hG = 1.054571817e-34 * 6.6743e-11 / np.pi
for L, claim in ((50e-6, 3e-33), (1e-12, 3e-10)):
    v = hG * J / L**3; say(f"heating at L={L:g} m", .5 < v / claim < 2, f"{v:.2e} W/kg against {claim:g}")

# 7. Example B's force: how good is 1/r, and what happens beyond its window?
#    V(r)*4 pi r = (2/pi) int_0^inf Im-cut form: use spectral density along k = i kappa.
import mpmath as mp
cd = [1.2, 1.5, 1.8, 2.1, 2.4, 2.7, 3.0, 3.3]
def F(z, bb):
    o = mp.sqrt(1 + z) / (mp.sqrt(z) * mp.sqrt(z + bb))
    for c in cd: o /= mp.sqrt(1 + z / c)
    return o
def ratio(r, bb): return float(2 / mp.pi * mp.quadosc(lambda k: mp.sin(k * r) * k * F(k * k, bb), [0, mp.inf], omega=r))
bb = 1e-8; rs = (20, 200, 2000, 20000, 200000); out = [ratio(r, bb) for r in rs]
print("      Example B, b=1e-8: V(r)*(4 pi r) at r =", dict(zip(rs, np.round(out, 4))))
say("Example B is 1/r only inside a window; the tail dies off beyond b^-1/2 = 1e4", out[0] > .98 and out[-1] < .1)

# 8. The force range costs heating noise at the light cone only logarithmically: int |F| ds near s=0.
m = [2 * float(mp.quad(lambda z: abs(F(z, b_)), [0, b_, 10 * b_, 1e-3])) for b_ in (1e-6, 1e-9, 1e-12)]
say("cone weight grows like log(1/b), diverges for an exact pole", abs((m[2] - m[1]) - (m[1] - m[0])) < .05, str(np.round(m, 2)))
