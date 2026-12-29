"""Checks for REFERENCE.md: gap G, record error delta, shared reference of R levels.

Only the reference's charge levels matter. Keeper A's total charge t (record + reference)
is known to A for free, and inside sector t the record can take only the values i with
t - i in the list of reference levels. Everything below works sector by sector.
Run: OPENBLAS_NUM_THREADS=1 python reference.py   (about a minute)
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, cvxpy as cp
from scipy.optimize import minimize, minimize_scalar, brentq

rng = np.random.default_rng(1)

def phi(R, d):
    """The bound of Theorem A."""
    return 1.0 if d >= 1 / R else 1 - (np.sqrt(1 - d) - np.sqrt((R - 1) * d)) ** 2

def price(R, G):
    return brentq(lambda d: phi(R, d) - G, 0, 1 / R)

def co(G, M):
    """Cost with an unlimited reference and joint operations: TRADEOFF-BLIND, Theorem 1."""
    u = np.sqrt(1 + G) + np.sqrt(1 - G)
    return 1 - ((M - 2 + u) / M) ** 2

def star(R, d):
    """Rank-one measurement psi[g,k] and window amplitudes a attaining phi(R,d), 0<d<=1/R.
    Site 0 is the heavy level (sign +), the other N=R-1 are light (sign -)."""
    N = R - 1
    x, y = np.sqrt(d / N), np.sqrt(1 - d)
    cl2 = 1.0; ch2 = 2 * y / x - (N - 2)
    c2 = np.array([ch2] + [cl2] * N)
    a2 = 2 * (c2 * y**2 + x**2 * (c2.sum() - c2))
    s = a2.sum(); a2 /= s; c2 /= s
    z = np.array([1.0] + [-1.0] * N); a = np.sqrt(a2)
    psi = np.zeros((2, R, R))
    for g in (0, 1):
        zw = z if g == 0 else np.ones(R)          # signs under the wrong setting
        for k in range(R):
            psi[g, k] = -np.sqrt(c2[k]) * x * zw * zw[k] / a
            psi[g, k, k] = np.sqrt(c2[k]) * y / a[k]
    return a, z, psi

# ---------- 1. Theorem A attacked on random windows, and attained by the star window
worst = 0
for _ in range(4000):
    n = rng.integers(2, 6); a = np.sqrt(rng.dirichlet(np.ones(n) * rng.choice([.2, 1, 5])))
    z = np.exp(2j * np.pi * rng.random(n)) if rng.random() < .5 else rng.choice([-1, 1], n)
    V = rng.normal(size=(2 * n, n)) + 1j * rng.normal(size=(2 * n, n))
    if rng.random() < .7:                          # bias towards good records
        V = V * .3 + 3 * np.vstack([np.eye(n) - 1 / n, np.eye(n) - np.outer(z, np.conj(z)) / n])
    Q, _ = np.linalg.qr(V)                         # rows are <psi_gk|, complete
    p0 = abs(Q @ a) ** 2; p1 = abs(Q @ (a * z)) ** 2
    k = np.tile(np.arange(n), 2)
    W = abs(Q * a) ** 2; err = W.sum() - W[np.arange(2 * n), k].sum()
    worst = max(worst, abs(np.sum(np.maximum(p0 - p1, 0))) - phi(n, err))
assert worst < 1e-9
for R in range(2, 12):
    for f in (.01, .2, .7, 1.0):
        d = f / R; a, z, psi = star(R, d)
        assert np.allclose(np.einsum('gki,gkj->ij', psi, psi), np.eye(R))
        G = sum((psi[0] @ a) ** 2) - sum((psi[0] @ (a * z)) ** 2)
        e = sum(((psi[g, k] * a) ** 2).sum() - (psi[g, k, k] * a[k]) ** 2 for g in (0, 1) for k in range(R))
        assert abs(G - phi(R, d)) < 1e-9 and abs(e - d) < 1e-9
print("1. bound never broken in 4000 random windows; star window attains it for R=2..11")

# ---------- 2. full message protocol, entangled reference sum sqrt(p_r)|r r>, levels 0,1,3,5..
def simulate(M, R, d):
    a, z, psi = star(R, d)
    D = [0] + [2 * j + 1 for j in range(R - 1)]
    zM = (-1.0) ** np.arange(M)
    F = np.exp(2j * np.pi * np.outer(np.arange(M), np.arange(M)) / M) / np.sqrt(M)
    FB = np.exp(2j * np.pi * np.outer(np.arange(R), np.arange(R)) / R) / np.sqrt(R)
    P = np.zeros((2, 2)); err = np.zeros((M, M, M)); tot = np.zeros((M, M, M))
    full = [t for t in range(M + max(D)) if all(0 <= t - r < M for r in D)]
    for t in full:
        W = [t - r for r in D]
        for s in range(M):
            for b in range(R):
                ph = F[s, W] * FB[b]                     # S's and B's reported phases, undone by A
                for g in (0, 1):
                    A = psi[g] * (np.conj(ph) / abs(ph))[None, :]
                    for x in (0, 1):
                        amp = A @ (ph * a * (zM[W] if x else 1)) / np.sqrt(M)
                        P[x, g] += (abs(amp) ** 2).sum()
                    for ia, i in enumerate(W):           # equal labels; S's label is arbitrary
                        q = abs(A[:, ia]) ** 2 * a[ia] ** 2 / (M * R)
                        tot[:, i, i] += q.sum(); err[:, i, i] += q.sum() - q[ia]
    # unequal labels show t_A != t_B and equal labels outside full sectors are just read: no error
    assert tot.max() < 1 + 1e-9
    return P[0, 0] - P[1, 0], err.max(), len(full) / M
for M, R, d in ((8, 2, .2), (12, 3, .2), (16, 4, .1), (16, 4, .25)):
    G, e, f = simulate(M, R, d)
    assert abs(f - (1 - (2 * R - 3) / M)) < 1e-12 and abs(G - f * phi(R, d)) < 1e-9 and e <= d + 1e-9
    print(f"2. M={M} R={R}: simulated G={G:.4f} = (1-(2R-3)/M) phi, worst error {e:.4f} (target {d})")

# ---------- 3. exact optimum for a reference on given levels, best weights included (one SDP)
def ent(M, D, delta=None, G0=None, z=None):
    z = (-1.0) ** np.arange(M) if z is None else z
    P = cp.Variable(len(D), nonneg=True); cons = [cp.sum(P) == 1]; err = [0] * M; G = 0
    for t in range(min(D), M + max(D)):
        W = [i for i in range(M) if t - i in D]; n = len(W)
        if n < 2: continue
        E = [cp.Variable((n, n), PSD=True) for _ in W]; S = sum(E); Z = np.outer(z[W], z[W])
        cons.append(S + cp.multiply(Z, S) == cp.diag(cp.hstack([P[D.index(t - i)] for i in W])))
        G = G + (cp.sum(S) - cp.sum(cp.multiply(Z, S))) / M
        for a, i in enumerate(W):
            err[i] = err[i] + 2 * sum(E[k][a, a] for k in range(n) if k != a)
    err = [e for e in err if not isinstance(e, int)]
    if G0 is None:
        pr = cp.Problem(cp.Maximize(G), cons + [e <= delta for e in err])
    else:
        w = cp.Variable(); pr = cp.Problem(cp.Minimize(w), cons + [G >= G0] + [e <= w for e in err])
    pr.solve(solver="CLARABEL")
    return pr.value if pr.status.startswith("optimal") else np.nan

ds = (.01, .05, .1, .2, .3, .5)
print("\n3. M=2, entangled reference, exact (SDP). delta =", ds)
for R in (2, 3, 4, 6):
    v = [ent(2, list(range(R)), d) for d in ds]
    assert abs(v[-1] - np.cos(np.pi / (R + 1))) < 1e-6
    if R == 2: assert np.allclose(v, [np.sqrt(2 * d * (1 - 2 * d)) if d < .25 else .5 for d in ds], atol=1e-6)
    if R == 3: assert np.allclose(v, [2 * np.sqrt(d * (1 - 2 * d)) if d < .25 else .5**.5 for d in ds], atol=1e-6)
    print(f"   R={R}", " ".join(f"{q:.4f}" for q in v))
print("   any", " ".join(f"{2*np.sqrt(d*(1-d)):.4f}" for d in ds))

print("\n   M=4, entangled, best level set with largest gap 4 or less for R=2,3; consecutive for R=4,6")
from itertools import combinations
for R in (1, 2, 3, 4, 6):
    sets = [list(range(R))] if R in (1, 4, 6) else [[0] + list(c) for c in combinations(range(1, 5), R - 1)]
    row = []
    for d in ds:
        best = max((ent(4, D, d) if R > 1 else 0.0) for D in sets); assert best <= phi(R, d) + 1e-6; row.append(best)
    print(f"   R={R}", " ".join(f"{q:.4f}" for q in row))
print("   any (Theorem 1, TRADEOFF-BLIND)", " ".join(f"{brentq(lambda g: co(g,4)-d,0,1) if d<co(1,4) else 1:.4f}" for d in ds))

print("\n   least error at G=0.9, alternating sign: M=12, 24, 48, then the bound (reached as M grows)")
for R in (2, 3, 4, 6):
    row = []
    for M in (12, 24, 48):
        if R == 6 and M == 48: row.append(np.nan); continue
        row.append(np.nanmin([ent(M, D, G0=.9) for D in (list(range(R)), [0] + [2 * j + 1 for j in range(R - 1)])]))
    assert all(np.isnan(v) or v >= price(R, .9) - 1e-6 for v in row)
    print(f"   R={R}", " ".join(f"{q:.4f}" for q in row), f"| {price(R,.9):.4f}")
print("   unlimited", " ".join(f"{co(.9,M):.4f}" for M in (12, 24, 48)), "| 0")

# ---------- 4. M=2, separable reference: product weights p (A) and q (B). 2x2 blocks, so PPT = separable
def pt(E):
    return cp.bmat([[E[2 * (r // 2) + c % 2, 2 * (c // 2) + r % 2] for c in range(4)] for r in range(4)])
def sep2(p, q, delta):
    R = len(p); err = {}; G = 0; cons = []; z = np.array([1, 1, -1, -1.]); at = lambda v, r: v[r] if 0 <= r < R else 0
    for t in range(1, R):
        for s in range(1, R):
            pa, qb = [at(p, t), at(p, t - 1)], [at(q, s), at(q, s - 1)]
            E = {(k, l): cp.Variable((4, 4), PSD=True) for k in (0, 1) for l in (0, 1)}
            cons += [pt(X) >> 0 for X in E.values()]; S = sum(E.values())
            cons.append(S + cp.multiply(np.outer(z, z), S) == np.eye(4))
            G = G + 2 * np.sqrt(pa[0] * pa[1] * qb[0] * qb[1]) * S[0, 3]
            for i in (0, 1):
                for j in (0, 1):
                    m = 2 * i + j; w = 2 * pa[i] * qb[j]
                    err[i, j, 0] = err.get((i, j, 0), 0) + w * sum(E[1 - i, l][m, m] for l in (0, 1))
                    err[i, j, 1] = err.get((i, j, 1), 0) + w * sum(E[k, 1 - j][m, m] for k in (0, 1))
    pr = cp.Problem(cp.Maximize(G), cons + [e <= delta for e in err.values()]); pr.solve(solver="CLARABEL")
    return pr.value
print("\n4. M=2, separable reference, symmetric equal weights on both sides. delta =", ds)
v = [sep2([.5, .5], [.5, .5], d) for d in ds]
assert np.allclose(v, [4 * d * (1 - 4 * d) if d < .125 else .25 for d in ds], atol=1e-5)
print("   R=2", " ".join(f"{q:.4f}" for q in v))
v = [-minimize_scalar(lambda a: -sep2([a, 1 - 2 * a, a], [a, 1 - 2 * a, a], d), bounds=(.005, .4), method="bounded",
                      options=dict(maxiter=12)).fun for d in ds]
print("   R=3", " ".join(f"{q:.4f}" for q in v))
print("   any", " ".join(f"{4*d*(1-d):.4f}" for d in ds))

# ---------- 5. both references small and separable, M -> infinity: window weights p_r q_{r+d}
def windows(p, q):
    R = len(p); out = []
    for d in range(-R + 1, R):
        r = np.arange(max(0, -d), min(R, R - d)); out.append((p[r] * q[r + d], (-1.0) ** r))
    return out
def test_only(p, q):
    return sum(np.sqrt(max(w.sum() ** 2 - (w * z).sum() ** 2, 0)) for w, z in windows(p, q))
def cost(p, q, G0):
    cons = []; G = 0; e = 0
    for w, z in windows(p, q):
        n = len(w)
        if n < 2: continue
        E = [cp.Variable((n, n), PSD=True) for _ in w]; S = sum(E); Z = np.outer(z, z)
        cons.append(S + cp.multiply(Z, S) == np.diag(w)); G = G + cp.sum(S) - cp.sum(cp.multiply(Z, S))
        e = e + 2 * sum(E[k][a, a] for k in range(n) for a in range(n) if a != k)
    pr = cp.Problem(cp.Minimize(e), cons + [G >= G0]); pr.solve(solver="CLARABEL")
    return pr.value if pr.status.startswith("optimal") else np.nan
print("\n5. both sides R levels, long packet: best test | mean error at G=0.9, flat weights and best test weights | bound")
for R in (2, 3, 4, 6, 8):
    f = lambda v: -test_only(*(np.exp(u - u.max()) / np.exp(u - u.max()).sum() for u in (v[:R], v[R:])))
    bump = -((np.arange(R) - (R - 1) / 2) / (R / 3)) ** 2
    res = min((minimize(f, np.r_[bump, bump] * c + .1 * rng.normal(size=2 * R), method="BFGS") for c in (.3, 1, 2)), key=lambda r: r.fun)
    p, q = (np.exp(u - u.max()) / np.exp(u - u.max()).sum() for u in (res.x[:R], res.x[R:])); fl = np.ones(R) / R
    print(f"   R={R}: 1-G={1+res.fun:.2e} | flat test 1-G={1-test_only(fl,fl):.3f}, cost {cost(fl,fl,.9):.4f}, {cost(p,q,.9):.4f} | {price(R,.9):.4f}")

# ---------- 6. the same unknown phase on every run: earlier packets as the reference
def total_law(M, n, zlast, same=None):
    """Trace distance after losing only the total charge of n packets."""
    grids = np.indices((M,) * n).reshape(n, -1); T = grids.sum(0)
    s = zlast[grids[-1]] if same is None else np.prod(same[grids], axis=0)
    return sum(np.sqrt((T == t).sum() ** 2 - s[T == t].sum() ** 2) for t in range(n * (M - 1) + 1)) / M**n
print("\n6. persistent phase. Gap for the last run's sign when earlier runs have a known setting")
for M in (2, 4, 8):
    alt = (-1.0) ** np.arange(M); half = np.r_[np.ones(M // 2), -np.ones(M // 2)]
    print(f"   M={M}: alternating", " ".join(f"{total_law(M,n,alt):.3f}" for n in (1, 2, 3, 4)),
          "| same setting on every run: alternating", " ".join(f"{total_law(M,n,alt,alt):.3f}" for n in (2, 3, 4)),
          "half", " ".join(f"{total_law(M,n,half,half):.3f}" for n in (2, 3, 4)))
print("all assertions passed")
