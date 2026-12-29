"""Referee's checks for REVIEW7.md, on LOWER.md. Imports nothing from the note's own script.
Run: OPENBLAS_NUM_THREADS=1 python review7.py   (about a minute)
"""
import itertools, sys
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(77)
sec = lambda s: print('\n== ' + s)
cg = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)


# ---------------------------------------------------------------- 1. the separable side
def psis(M):
    """Rank-one rows (g,k,psi) at gap 1: psi = (R e_k + sqrt2 chi_g chi_g[k])/sqrt2."""
    z = np.array([1, -1] * (M // 2)); chi = np.array([np.ones(M), z]) / np.sqrt(M)
    R = np.eye(M) - chi.T @ chi
    return z, [(g, k, (R[k] + np.sqrt(2) * chi[g] * chi[g, k]) / np.sqrt(2)) for g in (0, 1) for k in range(M)]


def separable(M, three):
    """Build the instrument outright. Cube-root phases suffice. three=True includes S."""
    z, rows = psis(M); w3 = np.exp(2j * np.pi / 3)
    phases = np.array([(1,) + tuple(w3 ** t for t in c) for c in itertools.product(range(3), repeat=M - 1)])
    N = len(phases); four = np.exp(2j * np.pi * np.outer(np.arange(M), np.arange(M)) / M) / np.sqrt(M)
    Ss = four if three else np.ones((1, 1)); dS = Ss.shape[1]; D = dS * M * M
    tot = np.zeros((D, D), complex); wrong = np.zeros((2, dS, M, M)); right = np.zeros((2, 2))
    pk = np.zeros((2, D), complex)
    for x, g in enumerate((np.ones(M), z)):
        for i in range(M):
            pk[x, (i if three else 0) * M * M + i * M + i] = g[i] / np.sqrt(M)
    for s in Ss:
        for g, k, psi in rows:
            a = np.sign(psi) * np.sqrt(abs(psi)) * phases
            if three: a = a * np.sqrt(M) * s.conj()              # A undoes S's phase
            b = np.sqrt(abs(psi)) * phases.conj()
            V = np.einsum('s,ni,nj->nsij', s, a, b).reshape(N, D) / np.sqrt(N)
            tot += V.T @ V.conj()                                # effect sum v v^dagger
            d = (abs(V) ** 2).sum(0).reshape(dS, M, M)
            for h in range(2):
                e = d.copy(); e[(slice(None), k) if h == 0 else (slice(None), slice(None), k)] = 0
                wrong[h] += e
            for x in range(2): right[g, x] += (abs(V.conj() @ pk[x]) ** 2).sum()
    rem = np.eye(D) - tot; dg = np.diag(rem).real
    offd = abs(rem - np.diag(np.diag(rem))).max(); rd = dg.reshape(dS, M, M)
    eqrem = max(abs(rd[s, i, i]) for s in range(dS) for i in range(M))
    return right, offd, dg.min(), eqrem, wrong


def part1():
    sec('1. Separable instrument at gap 1, all label settings')
    for M, three in ((4, False), (4, True), (6, False), (6, True), (8, False)):
        r, off, mn, eq, w = separable(M, three)
        f = np.sqrt(2) / M * (1 + (M - 3) * (2 - np.sqrt(2)) / M)
        print(f' M={M} S included={three}: P(g|x)={np.round(r,9).tolist()} remainder off-diagonal {off:.0e}, least {mn:.3f},'
              f' on equal labels {eq:.0e}; worst error A {w[0].max():.6f} B {w[1].max():.6f}, formula {f:.6f}, 2.2427/M {2.2427/M:.6f}')
        assert abs(r - np.eye(2)).max() < 1e-9 and off < 1e-9 and mn > -1e-9 and eq < 1e-9 and abs(w.max() - f) < 1e-9
    bad = 0
    for M in range(2, 402, 2):                                   # closed form for any even M
        z, rows = psis(M); B = abs(np.array([p for _, _, p in rows])); k = np.array([k for _, k, _ in rows])
        W = B.T @ B; off = W[~np.eye(M, dtype=bool)].max()
        err = max(W[i, j] - (B[k == i, i] * B[k == i, j]).sum() for i in (0, 1) for j in range(M))
        f = np.sqrt(2) / M * (1 + (M - 3) * (2 - np.sqrt(2)) / M)
        bad = max(bad, abs(err - f), off - 1, f * M - 2.2427)
    print(' even M up to 400: largest deviation from formula / weight above 1 / excess over 2.2427/M:', f'{bad:.1e}'); assert bad < 1e-9


# ---------------------------------------------------------------- 2. Lemmas 1 and 2 under attack
def part2():
    sec('2. Lemmas 1 and 2, optimised attack')
    best = 0
    for n, m1, m2 in ((2, 1, 1), (3, 2, 2), (4, 2, 2), (5, 3, 3), (6, 4, 4), (8, 3, 5)):
        for _ in range(14):
            la, lb = rng.integers(-1, n, m1), rng.integers(-1, n, m2); g = rng.choice([-1, 1], n)
            Ka = np.ones((m1, n)); Kb = np.ones((m2, n))
            for r, i in enumerate(la): Ka[r, i] = 0 if i >= 0 else 1
            for r, i in enumerate(lb): Kb[r, i] = 0 if i >= 0 else 1
            def f(x):
                a = x[:m1 * n].reshape(m1, n); b = x[m1 * n:].reshape(m2, n)
                X = ((a * g) @ b.T); w = (a**2).sum(0) @ (b**2).sum(0)
                LA, LB = (Ka * a**2).sum(), (Kb * b**2).sum(); D = w + LA * LB; N = (X**2).sum()
                da = 2 * (X @ b) * g / D - N / D**2 * (2 * a * (b**2).sum(0) + 2 * Ka * a * LB)
                db = 2 * (X.T @ a) * g / D - N / D**2 * (2 * b * (a**2).sum(0) + 2 * Kb * b * LA)
                return -N / D, -np.concatenate([da.ravel(), db.ravel()])
            best = max(best, -minimize(f, rng.normal(size=(m1 + m2) * n), jac=True, method='L-BFGS-B').fun)
    print(f' Lemma 2: largest X/(w+L_A L_B) = {best:.4f}; the lemma allows 3'); assert best <= 3
    lo, hi = 9, -9
    for _ in range(4000):                                        # Lemma 1, imperfect tests, mixed outputs
        M = 2 * rng.integers(1, 5); z = np.array([1, -1] * (M // 2)); L = rng.integers(1, 9)
        r = cg(L, M) * 10 ** rng.uniform(-2, 0, (L, M)); G = np.array([np.ones(M), z])
        x = rng.integers(0, 2, L); out = rng.integers(-1, M, L)
        for l in range(L): r[l] -= rng.uniform(.0, 1.1) * G[x[l]] * (G[x[l]] @ r[l]) / M
        q = r.copy(); W = (abs(r)**2).sum()
        for l in range(L):
            if out[l] >= 0: q[l, out[l]] = 0
        E = (abs(q)**2).sum(); T = sum(abs(G[x[l]] @ r[l])**2 for l in range(L))
        lo = min(lo, ((abs(q @ G.T)**2).sum() - (W - E) / 2 + T) / W)
        Mx = q.T @ q.conj(); Rx = r.T @ r.conj()
        hi = max(hi, -np.linalg.eigvalsh(2 * Rx + 2 * np.diag((abs(r)**2).sum(0)) - Mx).min() / W)
    print(f' Lemma 1: least slack, first claim {lo:.4f}, matrix claim {-hi:.1e} (both must be >= 0)'); assert lo > -1e-12 and hi < 1e-10


# ---------------------------------------------------------------- 3. Lemma 3
def root(P):
    e, U = np.linalg.eigh(P); return (U * np.sqrt(np.clip(e, 0, None))) @ U.conj().T


def read(P, it=60):
    """Rows A with A^dagger A = P (row i labelled i), nearly the best; also returns L(P)."""
    S = root(P); A = S.copy()
    for _ in range(it):
        u, _, v = np.linalg.svd((np.diag(A).conj()[:, None] * S).conj().T); A = (u @ v).conj().T @ S
        # A = V S with V the unitary part of diag(A) S^dagger
    return A, (abs(A)**2).sum() - (abs(np.diag(A))**2).sum()


def damage(P, Q, depth):
    """U+E below a node for a random two-way tree that finishes with good reading."""
    n = len(P)
    if depth == 0:
        A, la = read(P, 25); B, lb = read(Q, 25)
        return la * np.trace(Q).real + lb * np.trace(P).real - la * lb
    k = rng.integers(2, 4); K = [cg(n, n) * rng.choice([.1, 1]) + np.diag(rng.normal(size=n) * 2) for _ in range(k)]
    K = [x.conj().T @ x for x in K]; T = np.linalg.inv(root(sum(K))); K = [T @ x @ T for x in K]
    if depth % 2: S = root(P); return sum(damage(S @ x @ S, Q, depth - 1) for x in K)
    S = root(Q); return sum(damage(P, S @ x @ S, depth - 1) for x in K)


def rhs3(P, Q, Lam):
    ix = np.ix_(Lam, Lam)
    return np.sqrt(max(read(P[ix])[1], 0) * max(read(Q[ix])[1], 0)) * np.sqrt(np.diag(P).real * np.diag(Q).real).sum()


def part3():
    sec('3. Lemma 3 on random trees and by optimisation')
    m = 9
    for _ in range(60):
        n = rng.integers(2, 5); s = 10 ** rng.uniform(-1.5, 0, (2, n)); X, Y = cg(n, n) * s[0], cg(n, n) * s[1]
        P, Q = X.conj().T @ X, Y.conj().T @ Y; d = damage(P, Q, int(rng.integers(0, 4)))
        for r in range(2, n + 1):
            for L in itertools.combinations(range(n), r):
                q = rhs3(P, Q, list(L)); m = min(m, d / q if q > 1e-9 else 9)
    def f(x, n):
        X, Y = x.reshape(2, n, n); P, Q = X.T @ X, Y.T @ Y
        A, la = read(P); B, lb = read(Q)
        return (la * np.trace(Q) + lb * np.trace(P) - la * lb) / (np.sqrt(la * lb) * np.sqrt(np.diag(P) * np.diag(Q)).sum() + 1e-12)
    o = min(minimize(f, rng.normal(size=2 * n * n), args=(n,), method='Nelder-Mead', options={'maxiter': 700}).fun for n in (2, 2, 3, 3) for _ in range(2))
    print(f' (U+E)/bound: least on random trees {m:.3f}, least by optimisation {o:.3f}; must be >= 1'); assert min(m, o) > 1 - 1e-6


# ---------------------------------------------------------------- 4. Lemma 4 on explicit trees
class Node:
    def __init__(s, P, Q, kids=(), who=0, leaf=None): s.P, s.Q, s.kids, s.who, s.leaf = P, Q, list(kids), who, leaf


def scale(t, x, who):
    P, Q = (t.P * x, t.Q) if who == 0 else (t.P, t.Q * x)
    return Node(P, Q, [scale(k, x, who) for k in t.kids], t.who, t.leaf)


def phi(t, eps):
    w = np.diag(t.P).real * np.diag(t.Q).real; W = w.sum()
    return (None if W < 1e-13 * np.trace(t.P).real * np.trace(t.Q).real else np.minimum(w, eps * W).sum() / W), W


def grow(P, Q, depth, big):
    n = len(P)
    if depth <= 0:                                               # read both labels, rank one, random answer
        who = depth + 1 if depth > -2 else None
        if depth == -2: return Node(P, Q, leaf=(np.argmax(np.diag(P).real), np.argmax(np.diag(Q).real), rng.integers(2)))
        X = [P, Q][-depth]; A, _ = read(X, 5); ks = [np.outer(a.conj(), a) for a in A]; who = -depth
    else:
        who = int(rng.integers(2)); X = [P, Q][who]; S = root(X); mode = rng.integers(3)
        if mode == 0:                                            # sharp question: makes zero-mass children
            c = rng.integers(2, size=n); Ks = [np.diag((c == v).astype(float)) for v in (0, 1)]
            ks = [k @ X @ k for k in Ks]
            if np.abs(sum(ks) - X).max() > 1e-12: ks = [S @ k @ S for k in Ks]
        else:
            k = big if mode == 1 else 2; K = [cg(1, n) * 10 ** rng.uniform(-2, 0, n) for _ in range(k)] + [np.eye(n) * .02]
            K = [x.conj().T @ x for x in K]; T = np.linalg.inv(root(sum(K))); ks = [S @ T @ x @ T @ S for x in K]
    ks = [k for k in ks if np.trace(k).real > 1e-12 * np.trace(X).real]
    return Node(P, Q, [grow(*((k, Q) if who == 0 else (P, k)), depth - 1, big) for k in ks], who)


stats = {'crossings': 0, 'zero': 0, 'sumfail': 0.}


def fix(t, eps, c):
    f, _ = phi(t, eps)
    if f is None or not t.kids or f <= c: return t               # f == c only by accident at the root of a path
    ph = [phi(k, eps)[0] for k in t.kids]; stats['zero'] += sum(p is None for p in ph)
    if not any(p is not None and p < c for p in ph):
        return Node(t.P, t.Q, [fix(k, eps, c) for k in t.kids], t.who)
    X = [t.P, t.Q][t.who]; Xs = [[k.P, k.Q][t.who] for k in t.kids]; lam = []
    mk = lambda x: Node(x, t.Q) if t.who == 0 else Node(t.P, x)
    for p, Xa in zip(ph, Xs):
        if p is None or p >= c: lam.append(1.); continue
        lo, hi = -60., 0.                                        # x=(1-lam)/lam; phi<c at x~0, >c at some x<=c/(f-c)
        Wv, Wk = phi(t, eps)[1], phi(mk(Xa), eps)[1]; hi = np.log(1.01 * c * Wk / ((f - c) * Wv)); lo = hi - 60
        assert phi(mk(np.exp(hi) * X + Xa), eps)[0] > c          # referee's explicit bound on where the crossing lies
        for _ in range(70):
            mid = (lo + hi) / 2
            if phi(mk(np.exp(mid) * X + Xa), eps)[0] > c: hi = mid
            else: lo = mid
        lam.append(1 / (1 + np.exp(hi))); stats['crossings'] += 1
    lam = np.array(lam);
    assert (1 / lam - 1).sum() <= c / (f - c) + 1e-9             # referee's bound: converges for infinitely many outcomes
    kap = 1 / (1 + (1 / lam - 1).sum()); new = []
    for a, la in enumerate(lam):
        s = kap / la
        if la == 1.: new.append(fix(scale(t.kids[a], kap, t.who), eps, c)); continue
        N = s * ((1 - la) * X + la * Xs[a])
        ks = [scale(k, s * (1 - la) + (kap if b == a else 0), t.who) for b, k in enumerate(t.kids)]
        x = Node(N, t.Q, ks, t.who) if t.who == 0 else Node(t.P, N, ks, t.who); new.append(x)
    return Node(t.P, t.Q, new, t.who)


def audit(t, z, tot):
    if t.leaf is not None:
        i, j, g = t.leaf; p, q = np.diag(t.P).real, np.diag(t.Q).real; D = np.outer(p, q); w = D.copy(); w[i, j] = 0
        v = [np.ones(len(z)), z][g]; tot += [np.trace(w), w.sum() - np.trace(w), (v @ (t.P * t.Q) @ v).real]; return
    X = [t.P, t.Q][t.who]; stats['sumfail'] = max(stats['sumfail'], abs(sum([k.P, k.Q][t.who] for k in t.kids) - X).max())
    for k in t.kids: audit(k, z, tot)


def stops(t, eps, c):
    f, W = phi(t, eps)
    if f is None or W < 1e-11 or abs(f - c) < 1e-6: return True  # below 1e-11 is rounding noise
    if not t.kids: return f > c
    return all(stops(k, eps, c) for k in t.kids)


def part4():
    sec('4. Lemma 4 on explicit trees'); worst = 0; before = 0
    for trial in range(60):
        n = int(rng.choice([4, 6])); z = np.array([1, -1] * (n // 2)); eps = rng.choice([1, 1.3]) / n; c = rng.uniform(eps + .02, .9)
        t = grow(np.eye(n) + 0j, np.eye(n) + 0j, 2, 14 if trial < 50 else 40)
        a, b = np.zeros(3), np.zeros(3); audit(t, z, a); before += not stops(t, eps, c)
        t2 = fix(t, eps, c); audit(t2, z, b); worst = max(worst, abs(a - b).max()); assert stops(t2, eps, c)
    print(f' 60 trees, {before} jumped over c before the change, none after; {stats["crossings"]} crossings, {stats["zero"]} zero-mass children;'
          f' largest change in E,U,T {worst:.0e}; worst failure of a split to add up {stats["sumfail"]:.0e}'); assert worst < 1e-9 and stats['sumfail'] < 1e-9


# ---------------------------------------------------------------- 5. Lemma 5: how sharp?
def node5(n, c=.01):
    """P=Q= e0e0+vv+d(1-vv) on one heavy label and n light ones; v flat. Explicit A,B reading."""
    v = np.ones(n) / np.sqrt(n); z = np.r_[1, -np.ones(n)]
    def run(d):
        A = np.vstack([np.r_[1, v] / np.sqrt(2), np.r_[1, -v] / np.sqrt(2),
                       np.hstack([np.zeros((n, 1)), np.sqrt(d) * (np.eye(n) - np.outer(v, v))])])
        TrP = np.sum; p = A**2; w = p.sum(0)**2; W = w.sum()
        # outputs follow the transcript: (+-,+-) -> (0,0); (+-,l) or (l,+-) -> (l,l); (k,l) -> (k,l)
        q = p[np.arange(2, n + 2), np.arange(1, n + 1)]; t = p[:2, 1:].sum(0)     # tail mass read rightly / left in +-
        E = W - 1 - (2 * q * t + q**2).sum(); U = TrP(p)**2 - W - (q.sum()**2 - (q**2).sum())
        r1 = A @ A.T; r2 = (A * z) @ A.T; T = np.minimum(r1**2, r2**2).sum()
        eps = E / W; Phi = np.minimum(w, eps * W).sum() / W
        return Phi, eps, U / W, T / W
    lo, hi = 0., 1.
    if run(0)[0] > c: return None
    for _ in range(40):
        m = (lo + hi) / 2
        if run(m)[0] < c: lo = m
        else: hi = m
    return run(hi)


def part5():
    sec('5. Lemma 5 against an explicit node with Phi=0.01')
    for n in (400, 800, 1600):
        P, e, U, T = node5(n); lb = .0011 / np.sqrt(e) - e
        print(f' n={n}: Phi={P:.4f} eps={e:.5f} T/W={T:.4f} U/W={U:.3f}  lemma {lb:.4f}  ratio {U/lb:.0f}  (U/W)*sqrt(eps)={U*np.sqrt(e):.3f}')
        assert U >= lb and T <= .01 and e <= 1 / 200


# ---------------------------------------------------------------- 6. constants, protocols, crossover
def K_of(e, M, c, al, be, s):
    """u >= returned value, for a perfect test, with the note's own steps and free constants."""
    eps = max(al * e, 1 / M); eta = be * eps
    if eps >= c or eta >= 1 or 2 * c * be >= 1 - eta: return 0
    Y = (np.sqrt(1 - eta) - np.sqrt(2 * c * be))**2
    X = (Y - 2 * (1 + 1 / s) * c) / (1 + s); LL = X / 6 - c
    if LL <= 0: return 0
    good = 1 - e / (c - eps) - e / eta
    return max(0, good) * max(0, np.sqrt(LL) * c / np.sqrt(eps) - eta) / M


def part6():
    sec('6. Constants of Theorem A, protocols, crossover')
    A = (np.sqrt(.485) - np.sqrt(.02))**2; B = (.308 - .04) / 2; C = .134 / 6 - .01
    print(f' 0.4875>=0.485; {A:.4f}>=0.308; {B:.4f}; {C:.5f}>=0.0123; {np.sqrt(.0123)*.01:.6f}>=0.0011; eps^1.5<={(1/200)**1.5:.2e};'
          f' {5/8*.00055:.3e}>=3.4e-4; /sqrt8 {5/8*.00055/np.sqrt(8):.3e}; ^(2/3) {(1.2e-4)**(2/3):.2e}')
    c0 = np.sqrt(2) * (3 - np.sqrt(2))
    d1 = .5 * (1.2e-4)**(2/3); M1 = (3.4e-4 / (1.2e-4)**(2/3))**-6
    print(f' limit of M*delta_sep = {c0:.4f}. With 1.7e-4 the bound passes it at M={(c0/1.7e-4)**3:.1e};'
          f' for M>{M1:.1e} the proof gives {d1:.2e} M^(-2/3), which passes it at {(c0/d1)**3:.1e}')
    print(f' largest proved difference LOCC-separable, with the better constant: {max(d1*M**(-2/3)-c0/M for M in np.logspace(9,13,4001)):.1e}')
    def slack(x, M):                                             # smallest max(e,u)/2 over e, times M
        c, al, be, s = np.exp(x); es = np.logspace(-9, -1, 260)
        return min(max(e, K_of(e, M, c, al, be, s)) for e in es) / 2 * M
    for M in (1e5, 1e6, 3e6, 1e7, 1e8):
        b = max(-minimize(lambda x: -slack(x, M), np.log([.015, a, b, .3]), method='Nelder-Mead', options={'maxiter': 250}).fun for a, b in ((3, .7), (1.5, 2)))
        print(f'   same proof, tuned constants, t=0, M={M:.0e}: M*delta >= {b:.3f}  (separable {c0:.3f})')
    r = 9e9; r2 = 9e9
    for M in np.unique(2 * np.logspace(2, 9, 200).astype(int)):
        for s in np.unique(2 * np.logspace(0, np.log10(M / 2), 40).astype(int)):
            e = 1 - ((s - 2 + np.sqrt(2)) / s)**2; u = s / M * (s - 1) / s * M / (M - 1)     # u at most: all pairs in a block spoiled
            if e <= 1 / 1600: r = min(r, u * M * (np.sqrt(e) if 8 * e * M > 1 else M**-.5) / (1.2e-4 if 8 * e * M > 1 else 3.4e-4))
            r2 = min(r2, max(e, u) * M**(2/3) / 3.4e-4)
    print(f' block protocols, M up to 2e9: least (u sqrt(e) M)/bound {r:.0f}, least max(e,u)/bound {r2:.0f}; none violates')


def part7():
    sec('7. Theorem B: does the block protocol satisfy the hypothesis as printed?')
    M, s = 8, 4
    print(f' M={M}, s={s}: a path with different blocks ends with diagonal P,Q, trace product {s*s}, W=0, U=0. The only earlier diagonal nodes'
          ' also lie on equal-block paths.\n So "U >= kappa TrP TrQ on every path" fails for every kappa>0. The proof only needs paths with W>0.')


for f in ([globals()["part"+k] for k in sys.argv[1:]] or (part1, part2, part3, part4, part5, part6, part7)):
    f(); sys.stdout.flush()
