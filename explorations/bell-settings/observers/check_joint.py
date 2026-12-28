#!/usr/bin/env python3
"""Numerical attack on the 'joint blocks are essential' claim. See JOINT-NUMBERS.md.

numpy/scipy only, single thread is enough, under two minutes.
CHSH(f,g) = sum_{+-} max_B tau[(A0 +- A1) B].  PPT values carry certified lower and upper bounds.
"""
import itertools, os, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
from math import comb
import numpy as np
from scipy.optimize import minimize
from scipy.stats import binom

herm = lambda M: (M + M.conj().T) / 2
n1 = lambda M: abs(np.linalg.eigvalsh(herm(M))).sum()
op = lambda M: abs(np.linalg.eigvalsh(herm(M))).max()

def clip(M):
    w, v = np.linalg.eigh(herm(M))
    return (v * np.clip(w, -1, 1)) @ v.conj().T

def pt(M, dims, S):
    m = len(dims); p = list(range(2 * m))
    for i in S: p[i], p[m + i] = p[m + i], p[i]
    return M.reshape(tuple(dims) * 2).transpose(p).reshape(M.shape)

def pptnorm(C, dims, tol=2e-5, it=1500):
    """max Tr CB with B and every block partial transpose of B in the operator unit ball (ADMM).
    lower: a feasible B.  upper: the dual split C = sum Y_S, bound sum ||Y_S^{T_S}||_1."""
    D = len(C); live = [i for i, d in enumerate(dims) if d > 1]
    cs = [()] + [S for r in range(1, len(live)) for S in itertools.combinations(live[1:], r)]
    L = len(cs); sc = np.linalg.norm(C) / np.sqrt(D)
    if sc < 1e-13: return 0., 0.
    if L == 1: return (n1(C),) * 2
    C0 = C / sc; proj = lambda M, S: pt(clip(pt(M, dims, S)), dims, S)
    P = [proj(C0, S) for S in cs]; U = [np.zeros_like(C0) for _ in cs]; lo, up = 0, 1e9
    for k in range(it):
        B = sum(p - u for p, u in zip(P, U)) / L + C0 / L
        for i, S in enumerate(cs):
            Q = proj(B + U[i], S); U[i] = U[i] + B - Q; P[i] = Q
        if k % 20 == 19:
            M = sum(P) / L; M = M / max([1] + [op(pt(M, dims, S)) for S in cs])
            lo = max(lo, np.real(np.vdot(C0, M))); R = (C0 - sum(U)) / L
            up = min(up, sum(n1(pt(U[i] + R, dims, S)) for i, S in enumerate(cs)))
            if up - lo < tol * D: break
    return lo * sc, up * sc

# ---------- 1. scaling limit at rational commutator phase: clock and shift matrices
sq = lambda x: np.where(np.cos(x) > 0, 1., -1.)

def torus(q, ps, al, be):
    """A0 = f(sum X_i), A1 = g(sum Z_i), block i has commutator phase 2 pi p_i / q."""
    a = np.arange(q); G = np.meshgrid(*[a] * len(ps), indexing='ij')
    F = np.exp(2j * np.pi * np.outer(a, a) / q) / np.sqrt(q); FF = np.ones((1, 1))
    for _ in ps: FF = np.kron(FF, F)
    x = 2 * np.pi * (al + sum(G)) / q; z = 2 * np.pi * (be + sum(p * g for p, g in zip(ps, G))) / q
    return np.diag(sq(x.ravel())), (FF * sq(z.ravel())) @ FF.conj().T

def torus_value(q, ps, no=2):
    v = np.zeros(2)
    for i, j in itertools.product(range(no), repeat=2):
        A, B = torus(q, ps, (i + .37) / no, (j + .37) / no)
        for s in (1, -1): v += pptnorm(A + s * B, [q] * len(ps))
    return v / (no * no * q ** len(ps))

# ---------- 2. sign-balancing upper bound, Gaussian commutators, m equal blocks
def smooth_sq(x, d):
    if d == 0: return sq(np.ravel(x))
    k = np.arange(1, 200, 2); sg = np.where((k // 2) % 2 == 0, 1, -1)
    return (4 / np.pi * sg / k * np.exp(-d * d * k * k / 2)) @ np.cos(np.outer(k, np.ravel(x)))

def Jcurve(d, q=31, no=3):
    """unrestricted CHSH of the two square waves against commutator phase 2 pi p/q; d = noise in phase units"""
    a = np.arange(q); F = np.exp(2j * np.pi * np.outer(a, a) / q) / np.sqrt(q); out = []
    for p in range(q // 2 + 1):
        v = 0
        for i, j in itertools.product(range(no), repeat=2):
            f = smooth_sq(2 * np.pi * ((i + .37) / no / q + p * a / q), d)
            g = smooth_sq(2 * np.pi * ((j + .37) / no / q + a / q), d)
            A1 = (F * g) @ F.conj().T
            v += n1(np.diag(f) + A1) + n1(np.diag(f) - A1)
        out.append(v / no ** 2 / q)
    return 2 * np.pi * np.arange(q // 2 + 1) / q, np.array(out)

# ---------- 3. exact finite n, total spin sectors of each block
def spinx(j2):
    d = j2 + 1; j = j2 / 2; m = j - np.arange(d); sp = np.zeros((d, d))
    for i in range(1, d): sp[i - 1, i] = np.sqrt(j * (j + 1) - m[i] * (m[i] + 1))
    w, v = np.linalg.eigh((sp + sp.T) / 2); return m, v[:, np.argsort(-w)]

def finite(blocks, s, f, g):
    """Alice outputs signs f(y), g(y) of y = J + N(0,s^2); Bob PPT across blocks."""
    n = sum(blocks); c = np.arange(n + 1) - n / 2
    if s:
        y = np.linspace(-n / 2 - 5 * s, n / 2 + 5 * s, 20 * int(n / s + 10) + 1)
        K = np.exp(-(y[:, None] - c) ** 2 / (2 * s * s)); K /= K.sum(0)
        f, g = f(y) @ K, g(y) @ K
    else: f, g = f(c), g(c)
    per = [[(j2, (comb(k, (k - j2) // 2) - (comb(k, (k - j2) // 2 - 1) if k > j2 else 0)) * (j2 + 1) / 2 ** k)
            for j2 in range(k % 2, k + 1, 2)] for k in blocks]
    tot = np.zeros(2)
    for sec in itertools.product(*per):
        w = np.prod([x[1] for x in sec]); ms = np.zeros(1); R = np.ones((1, 1))
        for j2, _ in sec:
            m, v = spinx(j2); ms = (ms[:, None] + m).ravel(); R = np.kron(R, v)
        i = np.rint(ms + n / 2).astype(int); A0 = (R * f[i]) @ R.T; A1 = np.diag(g[i])
        for sg in (1, -1): tot += w / len(i) * np.array(pptnorm(A0 + sg * A1, [j2 + 1 for j2, _ in sec], 1e-4, 600))
    return tot

# ---------- 4. product measurements, perfect counting
def cond(n, c):
    p = (1 + c) / 2; T = np.zeros((n + 1, n + 1)); w = binom.pmf(np.arange(n + 1), n, .5)
    for r in range(n + 1):
        T[:, r] = w[r] * np.convolve(binom.pmf(np.arange(r + 1), r, p), binom.pmf(np.arange(n - r + 1), n - r, 1 - p))
    return T

def majority(n, x):
    f = np.where(np.arange(n + 1) > n / 2, 1., -1.)
    return sum(abs(f @ cond(n, np.cos(b)) + s * (f @ cond(n, np.sin(b)))).sum() for b, s in zip(x, (1, -1)))

# ---------- 5. dense 2^n check with explicit Bob projectors
X = np.array([[0, 1], [1, 0.]]); Z = np.diag([1., -1.]); I2 = np.eye(2)
def kron(L):
    o = np.ones((1, 1))
    for a in L: o = np.kron(o, a)
    return o
def count_obs(n, axis, f):
    J = sum(kron([axis if i == j else I2 for j in range(n)]) for i in range(n)) / 2
    w, v = np.linalg.eigh(J); return (v * f(np.rint(2 * w) / 2)) @ v.T
def dense_majority(n, x):
    A = [count_obs(n, a, lambda m: np.where(m > 0, 1., -1.)) for a in (Z, X)]; v = 0
    for b, s in zip(x, (1, -1)):
        P = [(I2 + t * (np.cos(b) * Z + np.sin(b) * X)) / 2 for t in (1, -1)]
        for o in itertools.product((0, 1), repeat=n):
            E = kron([P[i] for i in o]); v += abs(np.trace((A[0] + s * A[1]) @ E)) / 2 ** n
    return v
def dense_pairs(n, adaptive=True, s=0.):
    """n odd, Alice outputs the best guess of the parity of her count.  Bob: Bell measurement on each pair,
    then one leftover qubit.  The leftover basis depends on the pair outcomes only if adaptive (one-way LOCC)."""
    def par(m):
        if s == 0: return (-1.) ** np.rint(m - n / 2)
        y = np.linspace(-6 * s, 6 * s, 4001); w = np.exp(-y * y / 2 / s / s); w /= w.sum()
        return np.array([w @ sq(np.pi * (v - n / 2 + y)) for v in m])
    A0, A1 = count_obs(n, X, par), count_obs(n, Z, par)
    bell = np.array([[1, 0, 0, 1], [1, 0, 0, -1], [0, 1, 1, 0], [0, 1, -1, 0]]) / np.sqrt(2)
    xx, zz = [1, -1, 1, -1], [1, 1, -1, -1]; val = 0
    for t in (1, -1):
        for o in itertools.product(range(4), repeat=n // 2):
            a, b = np.prod([xx[i] for i in o]), np.prod([zz[i] for i in o])
            axis = (a * X + t * b * Z if adaptive else X + t * Z) / np.sqrt(2)
            for u in (1, -1):
                E = kron([np.outer(bell[i], bell[i]) for i in o] + [(I2 + u * axis) / 2])
                val += abs(np.trace((A0 + t * A1) @ E)) / 2 ** n
    return val

if __name__ == "__main__":
    t0 = time.time(); ok = True
    def show(name, v, lo, hi):
        global ok
        good = lo <= v <= hi; ok &= good; print(f"{'ok ' if good else 'BAD'} {name}: {v:.5f}  expected [{lo}, {hi}]", flush=True)
    print("1. Two and three blocks, clock-shift matrices, square waves. Phases are 2 pi p/8 (or /3).")
    J = [2.] + [torus_value(8, (p,))[0] for p in range(1, 5)]
    print("   one block, p=0..4:", np.round(J, 4))
    for ps in [(1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3), (1, 4)]:
        lo, up = torus_value(8, ps); s = sum(ps) % 8
        print(f"   p={ps}: joint {J[min(s, 8 - s)]:.4f}, PPT in [{lo:.5f}, {up:.5f}], sign-flip bound {J[abs(ps[0]-ps[1])]:.4f}")
        show("PPT minus sign-flip bound", lo - J[abs(ps[0] - ps[1])], -.3, 1e-4)
    show("PPT p=(1,2)", torus_value(8, (1, 2))[0], 2.3690, 2.3694)
    print("2. Sign-flip upper bound, Gaussian block commutators, m equal blocks, best period (noise c n^{1/4})")
    rng = np.random.default_rng(0); ts = [.5, 1, 1.4, 2, 2.8, 4, 5.6, 8]; ms = (1, 2, 4, 6, 8, 10); tab = {}
    for c in (0., .05, .1, .2):
        cur = [Jcurve(t * c) for t in ts]
        for m in ms:
            e = np.array([(1,) + x for x in itertools.product([1, -1], repeat=m - 1)])
            S = rng.normal(size=(1500, m)) / (2 * np.sqrt(m)) @ e.T
            tab[c, m] = max(np.interp(abs((t * t * S + np.pi) % (2 * np.pi) - np.pi), *cv).min(1).mean() for t, cv in zip(ts, cur))
        print(f"   c={c}: " + "  ".join(f"m={m} {tab[c, m]:.4f}" for m in ms), flush=True)
    show("c=0.05, one block", tab[.05, 1], 2.36, 2.41); show("c=0.05, ten blocks", tab[.05, 10], 1.99, 2.005)
    print("3. Exact finite n, Alice reports sign(y + d) with a best offset d for each axis")
    th = lambda d: (lambda y: np.where(y + d > 0, 1., -1.))
    for bl, s, d, a, b in [((8,), .4, (.570, .424), 2.1346, 2.1348), ((4, 4), .4, (.434, -.576), 2.0858, 2.0862),
                           ((8,), .5, (.600, .350), 2.0275, 2.0278), ((4, 4), .5, (.616, -.239), 1.991, 2.0),
                           ((12,), .5, (.585, .354), 2.0541, 2.0543)]:
        lo, up = finite(bl, s, th(d[0]), th(d[1])); print(f"   blocks {bl}, s={s}: certified [{lo:.5f}, {up:.5f}]"); show("value", lo, a, b)
    print("4. Product measurements, noiseless totals, Alice majority, Bob keeps every outcome")
    for n, e in [(1, 2.82843), (3, 2.47487), (5, 2.31046), (7, 2.24227), (21, 2.12788), (81, 2.06327)]:
        o = min((minimize(lambda x: -majority(n, x), [np.pi / 2 - d, -np.pi / 2 + d], method='Nelder-Mead',
                          options=dict(maxiter=60 if n > 50 else 100)) for d in (1 / n ** .5, np.pi / 4)), key=lambda o: o.fun)
        show(f"n={n} (excess*sqrt n = {(-o.fun - 2) * n ** .5:.3f})", -o.fun, e - 2e-4, e + 2e-4)
        if n in (3, 5): show("   same angles, dense 2^n matrices", dense_majority(n, o.x) + o.fun, -1e-9, 1e-9)
    print("5. Blocks of two, odd n, parity of the count, dense 2^n matrices")
    for n in (3, 5): show(f"n={n} pairs then leftover qubit, one-way LOCC", dense_pairs(n), 2.82842, 2.82843)
    show("n=5 with no communication between blocks", dense_pairs(5, False), 0, 2.0001)
    show("n=5 LOCC, noise s=0.30", dense_pairs(5, True, .30), 2.2875, 2.2877)
    show("n=5 LOCC, noise s=0.35", dense_pairs(5, True, .35), 1.9, 2.0)
    print("ALL OK" if ok else "FAILURES", f"{time.time() - t0:.0f}s")
