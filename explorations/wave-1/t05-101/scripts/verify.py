"""Checks every numbered claim in README.md. Usage: python verify.py   (about 10 seconds, one core)"""
import numpy as np
from fractions import Fraction
from scipy.optimize import minimize, brentq
from lib import generator, modes, bohr, traceless, random_jumps, sacrifice

rng = np.random.default_rng(101)
sz = np.diag([1.0, -1.0]); sx = np.array([[0, 1.0], [1, 0]])


def ok(name, cond, info=""):
    print(("PASS  " if cond else "FAIL  ") + name, info)
    if not cond: raise SystemExit(1)


# 0. Known Zeno result: Itano et al. 1990, Table I, calculated column, by simulating rotate-then-look.
table = {1: 1.0, 2: 0.5, 4: 0.375, 8: 0.2346, 16: 0.1334}
worst = 0
for N, val in table.items():
    c, s = np.cos(np.pi / N / 2), np.sin(np.pi / N / 2)
    U = np.array([[c, -1j * s], [-1j * s, c]]); r = np.diag([1.0 + 0j, 0])
    for _ in range(N): r = np.diag(np.diag(U @ r @ U.conj().T))
    worst = max(worst, abs(r[1, 1].real - val))
ok("0  Itano et al. Zeno table reproduced", worst < 6e-5, f"largest gap {worst:.1e}")


# 1. Theorem A, two levels. Kill test: push gamma^2/(w^2-w'^2) as low as possible.
def qubit_ratio(v, feedback=0.0):
    A = v.reshape(2, 2, 2, 2); jumps = [traceless(a[0] + 1j * a[1]) for a in A]
    H = sz / 2 * (1 - feedback)                       # natural frequency is 1; feedback hides extra energy
    g, f = modes(H, jumps); i = np.argmax(f)
    return 9.0 if f[i] < 0.05 or 1 - f[i] ** 2 < 1e-6 else g[i] ** 2 / (1 - f[i] ** 2)


def push(fun, n, tries, **kw):
    return min(minimize(fun, rng.normal(size=n) * 0.4, args=tuple(kw.values()), method="Nelder-Mead",
                        options=dict(maxiter=1500, xatol=1e-9, fatol=1e-11)).fun for _ in range(tries))


planted = push(qubit_ratio, 16, 3, feedback=0.1)
ok("1a planted violation (hidden energy term) is caught", planted < 0.9, f"ratio {planted:.3f} < 1")
honest = push(qubit_ratio, 16, 12)
ok("1b two levels: limit holds and is reached", 1 - 1e-6 < honest < 1.01, f"smallest ratio {honest:.6f}")

# 2. Theorem B. The sum rule and its constant.
for herm in (True, False):
    top = 0; low = 0; gap = 0
    for _ in range(2500):
        d = int(rng.integers(2, 6)); H = np.diag(rng.normal(size=d)); H = traceless(H)
        J = random_jumps(rng, d, int(rng.integers(1, 4)), herm); g, f = modes(H, J)
        D = generator(0 * H, J); lost = (bohr(H) ** 2).sum() - (f ** 2).sum()
        gap = max(gap, abs(lost - (np.trace(D @ D).real - (g ** 2).sum())) / (1 + np.linalg.norm(D) ** 2))
        c = 1 / (2 * (d - 1)) if herm else max(0.5 if d == 2 else 0, (d + 3) / (2 * d * d))
        top = max(top, np.trace(D @ D).real / (c * np.trace(D).real ** 2)); low = min(low, lost / (bohr(H) ** 2).sum())
    ok(f"2{'a' if herm else 'b'} sum rule, {'Hermitian' if herm else 'any traceless'} jumps",
       gap < 1e-10 and top < 1 + 1e-9 and (low > -1e-9 or not herm), f"identity to {gap:.0e}, bound used up to {top:.4f}, least {low:.1e}")
H = np.diag([1.0, 0.2, -1.2]); g, f = modes(0.99 * H, [0.01 * np.diag([1.0, 0, -1])])
lost = (bohr(H) ** 2).sum() - (f ** 2).sum()
ok("2c planted violation is caught", lost > g.sum() ** 2 / 4 - (g ** 2).sum(), f"{lost:.3f} > {g.sum()**2/4:.1e}")
for d in (3, 6, 12):
    E = np.sort(rng.normal(size=d)); G = 1e-3 * np.diff(E).min()
    g, f = modes(np.diag(E), [np.sqrt(G) * np.ones((d, d)) / d])
    r = ((bohr(np.diag(E)) ** 2).sum() - (f ** 2).sum()) / (g.sum() ** 2 / (2 * (d - 1)) - (g ** 2).sum())
    ok(f"2d constant is reached, {d} levels", abs(r - 1) < 0.02, f"used {r:.4f}")
E = np.sort(rng.normal(size=8)); g, f = modes(np.diag(E), [np.sqrt(1e-3 * np.diff(E).min()) * np.ones((8, 8)) / 8])
r = ((bohr(np.diag(E)) ** 2).sum() - (f ** 2).sum()) / (g.sum() ** 2 / (2 * 9))
ok("2e averaged law nearly reached, 8 levels", 0.998 < r < 1, f"used {r:.4f} of S^2/(2(d+1))")

# 3. Theorem C. One energy level is given up; the rest tick slowly and cleanly.
s = 0.1; G = 1e4; phi = np.array([s, np.sqrt(1 - 2 * s * s), s]); w1 = np.sqrt(1 - 2 * s * s)
g, f = modes(np.diag([1.0, 0, -1]), [np.sqrt(G) * np.outer(phi, phi)]); i = np.argmax(f); e = 1 - w1
ok("3a spin-1 clock beats the registry's limit", abs(f[i] / 2 - w1) < 1e-6 and g[i] < 1e-4 * 2 * np.sqrt(e * (2 - e)),
   f"slowed by {1-f[i]/2:.5f}, scrambles at {g[i]:.1e}, claimed minimum {2*np.sqrt(e*(2-e)):.2f}")
sides = f[(f > 0.5) & (f < 1.5)]
ok("3b its other transitions slow by the same fraction", np.abs(sides - w1).max() < 1e-6)
for d in (3, 4, 6):
    e = 0.003; E, m, phi = sacrifice(rng.normal(size=d), e); G = 1e6
    H = np.diag(E); g, f = modes(H, [np.sqrt(G) * np.outer(phi, phi)]); slow = g < G / 4
    want = np.array([(1 - e) * (E[a] - E[b]) for a in range(d) for b in range(d) if a != b and m not in (a, b)])
    miss = max(np.abs(f[slow] - x).min() for x in want)
    rate = np.array([4 * e * E[j] * (E[j] - E[m]) / G for j in range(d) if j != m])
    ok(f"3c random {d}-level clock, {len(want)//2} surviving transitions", miss < 1e-8 and abs(phi @ phi - 1) < 1e-9
       and g[slow].max() < 6 * rate.max(), f"frequency error {miss:.0e}, worst scrambling {g[slow].max():.0e}")
a = 0.3; q3 = np.array([0, np.cos(a), np.sin(a)]); G = 1e4
g, f = modes(np.diag([0, 0, 1.0]), [np.sqrt(G) * np.outer(q3, q3)]); i = np.argmin(abs(f - np.cos(a) ** 2)); e = np.sin(a) ** 2
ok("3d levels 0,0,1: one tick slowed cleanly", abs(f[i] - np.cos(a) ** 2) < 1e-6 and g[i] < 1e-3 * np.sqrt(e * (2 - e)))

# 3b. Theorem E. Nothing sacrificed: both ticks of levels 0,0,1 slow alike and both beat the registry's limit.
p, r = Fraction(1), Fraction(-4, 3)
def tie(q2):                                       # exact fractions: F, tr B, tr A, (g+ - g-)^2
    A11, A22 = (2 + p * p + q2) / 2, (1 + q2 + r * r) / 2
    B11, B22 = Fraction(1, 2) + p * p / 2 + 5 * q2 / 4, p * p / 4 + 3 * q2 / 2 + r * r - p * r
    cross = q2 * (p + r) / 2 * (r + p / 4)
    return (A11 - A22) * (B11 - B22) + 4 * cross, B11 + B22, A11 + A22, (A11 - A22) ** 2 + q2 * (p + r) ** 2
q2 = Fraction(17, 45); F, trB, trA, gap2 = tie(q2)
ok("3e exact tie condition and its sign change", F == 0 and trB == Fraction(27, 5) and gap2 == Fraction(88, 405) / 4 and
   tie(q2 + Fraction(1, 100))[0] * tie(q2 - Fraction(1, 100))[0] < 0)
rates = [(float(trA) + z * float(gap2) ** 0.5) / 2 for z in (1, -1)]
ok("3f both rates below the limit", max(rates) ** 2 < trB, f"ratios {rates[0]/float(trB)**.5:.4f}, {rates[1]/float(trB)**.5:.4f}")


def pair(q, s2, spoil=0.0):                  # the two ticks near frequency 1
    g, f = modes(np.diag([0, 0, 1.0 - spoil]), [np.sqrt(s2) * np.array([[1, q, 1], [q, -4 / 3, 0], [1, 0, 0]])])
    i = np.where(f > 0.5)[0]; return g, f, i[np.argsort(g[i])]


for s2 in (0.003, 0.001):
    q = brentq(lambda q: np.diff(pair(q, s2)[1][pair(q, s2)[2]])[0], 0.5, 0.75, xtol=1e-14)
    g, f, i = pair(q, s2); e = 1 - f[i]; rat = g[i] / np.sqrt(e * (2 - e)); still = abs(f) < 0.5
    ok(f"3g exact modes at s^2 = {s2}", abs(e[0] - e[1]) < 1e-12 and max(g[still]) < 5 * s2 and max(rat) < 0.8 and abs(e[0] / s2 ** 2 / 2.7 - 1) < 0.1
       and np.abs(f[still]).max() < 1e-10, f"q = {q:.6f}, both slow by {e[0]:.3e}, ratios {rat[0]:.3f}, {rat[1]:.3f}")
L0 = np.array([[1, q2 ** 0.5, 1], [q2 ** 0.5, -4 / 3, 0], [1, 0, 0]]); keep = [0, 1, 3, 4, 8]   # lower block and top filling
x, V = np.linalg.eigh(-generator(np.zeros((3, 3)), [L0])[np.ix_(keep, keep)].real)
A0 = np.array([[152 / 45, -q2 ** 0.5 / 3], [-q2 ** 0.5 / 3, 142 / 45]]) / 2; v1, v2 = np.linalg.eigh(A0)[1].T
link = np.append((np.outer(v1, v2) + np.outer(v2, v1)).ravel(), 0) / 2 ** 0.5; part = (V.T @ link) ** 2
ok("3j five still modes have different rates, the roots of the exact polynomial",
   np.abs(np.sort(np.roots(np.polymul([45, -179, 0], [90, -538, 716, -51])).real) - x).max() < 1e-9 and np.diff(x).min() > 0.05
   and 0.75 < part[1] < 0.77, "rates / s^2 = " + ", ".join(f"{abs(y):.4f}" for y in x) + f"; slow share of the pair's real part {part[1]:.3f}")
g, f, i = pair(q, s2, spoil=-0.01); ok("3h planted energy shift is caught", max(f[i]) > 1)

# 3c. N atoms watched only through their total spin along x: the N-fold tick has ratio 1/sqrt(2N-1).
def total(s, N): return sum(np.kron(np.kron(np.eye(2 ** j), s), np.eye(2 ** (N - 1 - j))) for j in range(N)) / 2
for N in (2, 3):
    g, f = modes(total(sz, N), [np.sqrt(0.05) * total(sx, N)]); i = np.argmax(f); rat = g[i] / np.sqrt(N * N - f[i] ** 2)
    ok(f"3i {N} atoms watched as a group", abs(rat - 1 / np.sqrt(2 * N - 1)) < 2e-3, f"ratio {rat:.4f}")

# 4. Theorem D. A hidden switch: every clock slows by the same fraction.
e = 0.02; k = 5.0; Hc = np.diag([1.3, 0.4, -0.2, -1.5]); sw = np.diag([1.0, 1 - 2 * e])
g, f = modes(np.kron(Hc, sw), [np.sqrt(k) * np.kron(np.eye(4), sx)]); W = bohr(Hc); W = W[W > 1e-9]
exact = [k - np.sqrt(k * k - (e * w) ** 2) for w in W]
ok("4  hidden switch slows all transitions alike", all(np.min(abs(f - (1 - e) * w) + abs(g - x)) < 1e-9 for w, x in zip(W, exact)))
K = 400.0
for N in (4, 9):                                   # N 'go' settings, one 'stop', equal Hermitian hopping
    n = N + 1; go = np.diag([1.0] * N + [0]); hop = []
    for a in range(n):
        for b in range(a):
            X = np.zeros((n, n)); X[a, b] = X[b, a] = 1; hop.append(np.sqrt(K / n) * np.kron(np.eye(2), X))
    g, f = modes(np.kron(sz / 2, go), hop); i = np.argmin(g + 9 * (f < 0.3)); pp = 1 / n
    ok(f"4b complete stops without feedback, {N} go + 1 stop", abs(f[i] - (1 - pp)) < 1e-5 and abs(g[i] * K / (pp * (1 - pp)) - 1) < 0.01)

# 5. Watching the energy itself, or any function of it: no slowing. Diagonal jumps can't slow every transition.
H = np.diag(rng.normal(size=4)); g, f = modes(H, [np.diag(rng.normal(size=4)) for _ in range(3)])
ok("5  watching energy changes no frequency", np.allclose(np.sort(f), np.sort(bohr(H)), atol=1e-10))

# 6. A timetable, for two levels: e*w at the weakest look that locks, (pi/2) e^2 w at full strength, 0 for a turning axis.
dl = 0.03; th = np.pi + dl; x = np.arccosh(1 / np.cos(dl)); R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
lam = np.linalg.eigvals(np.diag([1, np.exp(-2 * x)]) @ R); e = dl / th
ok("6a weakest timed looks lock the clock to the timetable", np.abs(lam + np.exp(-x)).max() < 1e-5,
   f"slowed by {e:.4f}; price is {x/th/np.sqrt(e*(2-e)):.3f} of the steady-watching limit, {x/th/e:.4f} of e*w")
lam = np.linalg.eigvals(np.diag([1, 0.0]) @ R); price = -np.log(np.abs(lam).max()) / th
ok("6b full-strength timed looks cost far less", lam[np.argmax(abs(lam))].real < 0 and abs(price / (np.pi / 2 * e * e) - 1) < 0.02,
   f"price is {price/(np.pi/2*e*e):.4f} of (pi/2) e^2 w")
for k in (1.0, 100.0):
    lam = np.linalg.eigvals(np.array([[0, -e], [e, -k]])); slow = -lam.real.max()
    ok(f"6c turning axis, k = {k:.0f}", np.abs(lam.imag).max() < 1e-12 and abs(slow * k / e ** 2 - 1) < 1e-3, f"scrambles at {slow:.1e}")

# 7. Oscillator: any jump linear in position and momentum leaves the mean frequency alone (truncated check).
n = 40; a = np.diag(np.sqrt(np.arange(1, n)), 1).astype(complex); ad = a.conj().T
al, be = 0.7 + 0.2j, -0.3 + 0.5j; L = al * a + be * ad; Ld = L.conj().T
drift = 0.5 * (Ld @ (a @ L - L @ a) + (Ld @ a - a @ Ld) @ L)
want = 0.5 * (abs(be) ** 2 - abs(al) ** 2) * a
ok("7  oscillator mean is damped or driven but never slowed", np.abs((drift - want)[:n - 4, :n - 4]).max() < 1e-12)

# 7b. Time that advances in random jumps of 1/K: slowdown grows with frequency, so it isn't universal.
K = 50.0; H = np.diag([1.0, 0.2, -1.2]); g, f = modes(0 * H, [np.sqrt(K) * np.diag(np.exp(-1j * np.diag(H) / K))])
pred = np.concatenate([[K * np.sin(x / K) * z for z in (1, -1)] for x in (0.8, 1.4, 2.2)])
ok("7b random time steps slow fast clocks more", all(np.min(abs(f - x)) < 1e-10 for x in pred))

# 8. Clock numbers used in README.md.
w = 2 * np.pi * 429.228e12; T = 118.0
for name, e in (("1 mm", 1.09e-19), ("Skytree, 450 m", 21.18 / 429.228e12), ("Earth's surface to far away", 6.96e-10)):
    r = w * np.sqrt(e * (2 - e))
    print(f"      {name}: e = {e:.3g}; two-level limit scrambles in {1/r:.2g} s; full-strength timed looks {1/(np.pi/2*e*e*w):.2g} s; "
          f"sacrifice needs G > {e*w*w*T:.1g}/s; half-speed-gap switch needs k > {(e*w)**2*T/2:.1g}/s")
print(f"      Skytree's own 20 ms fringes: two-level limit wrong by {0.02*w*np.sqrt(2*21.18/429.228e12):.1g}; "
      f"118 s clock with Earth's full slowdown: {T*w*np.sqrt(2*6.96e-10):.1g}")
print("All checks passed.")
