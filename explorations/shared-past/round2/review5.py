#!/usr/bin/env python3
"""Referee's own checks for REVIEW5.md (about a minute, one thread).  python3 review5.py [part letters]
a  boxed bound of PARTIAL-SHIFTS: search for a branch that breaks it; a counterexample to its stated scope; the floor
b  residue protocol: which signs it works for
c  dated records: a perfect test for EVERY balanced sign (partition by S, full simulation)
d  one secret offset, S and Alice joint: semidefinite search, and the inequality that repairs the proof
e  persistent offset: residues on a few runs
f  Lemma 8, Theorem 9 branch by branch, and Protocol 3 rebuilt from the words of PROTOCOLS.md
Only part f imports a reviewed script, to compare final numbers."""
import os, sys, time
os.environ['OPENBLAS_NUM_THREADS'] = '1'; os.environ['OMP_NUM_THREADS'] = '1'
import itertools, numpy as np
from scipy.optimize import minimize, linprog
rng = np.random.default_rng(5)
r2 = 2 ** .5
dco = lambda n: 1 - ((n - 2 + r2) / n) ** 2                         # one keeper, n slots, G=1
cg = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)


# ------------------------------------------------------------------ a
def branch(M, mu, p, A, B, good):
    """X, w, weight good-and-both-right, weight both-wrong.  p are complex S amplitudes, A[out,in], B[out,in]."""
    X = w = K = V = ea = eb = 0.
    i = np.arange(M)
    for g in range(M):
        for h in range(M):
            if mu[g, h] == 0: continue
            a, b = A[:, (i + g) % M], B[:, (i + h) % M]
            X += mu[g, h] * (abs((a * p) @ b.T) ** 2).sum()
            na, nb = (abs(a) ** 2).sum(0), (abs(b) ** 2).sum(0)
            ra, rb = abs(a[(i + g) % M, i]) ** 2, abs(b[(i + h) % M, i]) ** 2; q = abs(p) ** 2 * mu[g, h]
            w += (q * na * nb).sum(); V += (q * (na - ra) * (nb - rb)).sum(); K += good[g, h] * (q * ra * rb).sum()
            ea += (q * (na - ra) * nb).sum(); eb += (q * na * (nb - rb)).sum()
    return X, w, K, V, ea, eb


def part_a():
    print("a. boxed bound, branch by branch: largest (coherence lost)/(loss the box allows) over optimised branches (must be <= 1)")
    M = 4; I = np.arange(M)
    laws = {'known': np.eye(M) / M, 'window 2': (np.eye(M) + np.roll(np.eye(M), 1, 1)) / 8, 'uniform': np.ones((M, M)) / 16,
            'two windows of 2': np.kron([1, 0], [1, 1])[:, None] * np.kron([1, 0], [1, 1])[None] / 4, 'random': rng.dirichlet(np.ones(16)).reshape(4, 4)}
    for name, mu in laws.items():
        worst = 0
        for L in (1, 2, 4):
            near = np.min([np.roll(mu, s, axis=1) for s in range(-L + 1, L)], axis=0); N = -(-M // L)
            rat = np.where(near > 0, mu / np.where(near > 0, near, 1), np.inf)[mu > 0]
            for C in sorted(set(np.round(rat[np.isfinite(rat)], 9)))[:2]:
                good = (mu <= C * near * (1 + 1e-8)).astype(float)
                def f(v, full=False):
                    v = v.view(complex); X, w, K, V, ea, eb = branch(M, mu, v[:M], v[M:M + M * M].reshape(M, M), v[M + M * M:].reshape(M, M), good)
                    bad = 1 - K / w; bound = max(0, K ** .5 - (N * C * V) ** .5) ** 2 / w
                    if full: return (1 - X / w) / (1 - bound)
                    return -(1 - X / w) / (1 - bound + 1e-3) + 10 * max(0, .1 - bound)
                for t in range(3):
                    s = np.concatenate([np.ones(M) * (1 + 0j), (np.eye(M) + .3 * cg(M, M)).ravel(), (np.eye(M) + .3 * cg(M, M)).ravel()])
                    o = minimize(f, s.view(float), method='L-BFGS-B', options=dict(maxiter=40, maxfun=4000)); worst = max(worst, f(o.x, True))
        assert worst <= 1 + 1e-6; print(f"   {name:17s} {worst:.4f}")
    pi = [0, 1, 3, 2]; ov = 0                                        # uniform marginals, law NOT invariant under a common shift
    for x, y in itertools.product(range(4), repeat=2):
        s0 = {(x, (x + g) % 4, (x + pi[g]) % 4) for g in I}; i1 = (y - 2) % 4; s1 = {(y, (i1 + g) % 4, (i1 + pi[g]) % 4) for g in I}
        ov += len(s0 & s1)
    print(f"   h=pi(g), pi=(2 3), S moved two slots by the sender: readings shared by the two settings: {ov}. So G=1, delta=0, D_rec=0, while the box says G<=0")
    print("   floor for G=1, times M/w:", end='')
    for v in (256, 64, 16, 4, 2):
        w = 4096; M_ = w * v; f = max((1 - 2 * (L - 1) / w) / (-(-M_ // L) + 2) for L in range(1, w // 2)); print(f"  M/w={v}: {f*v:.3f}", end='')
    print()


# ------------------------------------------------------------------ b
def residues(M, c, rhos, z, kind):
    """S and Alice's class and Fourier readings, Bob's test on his class; returns G, error of k, largest incompleteness."""
    n = M // c; I = np.arange(M); om = np.exp(2j * np.pi / M); rows = []
    for t in range(c):
        cl = np.arange(t, M, c); u = np.ones(n) / n ** .5; y = u * (-1.) ** np.arange(n)
        for k in range(n):
            e = np.eye(n)[k]
            if kind == 'pair': R = e - u * u[k] - y * y[k]; vs = [(0, (R + r2 * u * u[k]) / r2), (1, (R + r2 * y * y[k]) / r2)]
            else: vs = [(0, u * u[k]), (1, e - u * u[k])]            # flat or not flat, then read
            for g, v in vs: full = np.zeros(M); full[cl] = v; rows.append((g, cl[k], full))
    Rm = np.array([v for *_, v in rows]); gs = np.array([g for g, *_ in rows]); ks = np.array([k for _, k, _ in rows])
    inc = abs(Rm.T @ Rm - np.eye(M)).max(); P = np.zeros((2, 2))
    for rho in rhos:
        for g in range(M):
            l = (I + g) % M; lb = (l + rho) % M
            for x in (0, 1):
                for s in range(M):
                    for t in range(c):
                        use = l % c == t
                        for q in range(n):
                            v = np.zeros(M, complex); v[lb[use]] = ((z if x else np.ones(M)) * om ** (-s * I) * om ** (-q * (l - t)))[use] / (M * M * n) ** .5
                            v *= om ** ((s + q) * np.arange(M)); a = abs(Rm @ v) ** 2   # wrap phases om^(qM)=1, om^(sM)=1
                            P[x, 0] += a[gs == 0].sum(); P[x, 1] += a[gs == 1].sum()
    P /= len(rhos) * M; err = sum((Rm[ks != j, j] ** 2).sum() for j in range(M)) / M
    return P[1, 1] - P[0, 1], err, inc, P.sum(1)


def part_b():
    print("b. residue protocol, relative shift in a window of c slots, g uniform: G, error on both rows")
    M, c = 12, 3; alt = (-1.) ** np.arange(M)
    h = rng.choice([-1, 1], c); anti = np.concatenate([h, -h, h, -h]).astype(float)
    bal = np.zeros(M)
    for t in range(c): bal[t::c] = rng.permutation([1, 1, -1, -1])
    unb = np.array([1., -1, 1, 1, 1, -1, 1, -1, -1, 1, -1, -1]); assert unb.sum() == 0
    for name, z, kind in (('alternating, sharp test', alt, 'pair'), ('z(i+c)=-z(i), sharp test', anti, 'pair'), ('balanced on classes, sharp', bal, 'pair'),
                          ('balanced on classes, flat test', bal, 'flat'), ('balanced overall only, flat', unb, 'flat')):
        G, e, inc, tot = residues(M, c, range(c), z, kind)
        assert inc < 1e-12 and np.allclose(tot, 1); print(f"   {name:32s} G={G:.4f} error {e:.4f}   (dco(4)={dco(4):.4f}, 2(n-1)/n^2={2*3/16:.4f})")
    G, e, inc, tot = residues(M, 1, [0], unb, 'flat'); print(f"   the last sign with the relative shift known exactly: G={G:.4f}, error {e:.4f} = 2(M-1)/M^2")


# ------------------------------------------------------------------ c
def partition(z, L):
    """Balanced blocks whose members are at least L apart round the circle; 4L | M.  At most 2L+2 blocks."""
    M = len(z); n = M // L; assert M % (4 * L) == 0 and z.sum() == 0; ed = [j * L for j in range(n)]
    arcs = lambda: [np.arange(ed[j], ed[j + 1] if j + 1 < n else ed[0] + M) % M for j in range(n)]
    for j in range(n * L + 1):
        if sum(z[a].sum() for a in arcs()[::2]) == 0: break
        ed[j % n] += 1
    else: raise AssertionError
    blocks = []
    for half in (arcs()[::2], arcs()[1::2]):
        K = max(map(len, half)); col = colour(half, z, K)            # each arc uses a colour once, signs spread evenly
        cols = [{a: s for (a, s), c in col.items() if c == k} for k in range(K)]
        S = lambda d: sum(z[s] for s in d.values())
        while True:
            pos = [k for k in range(K) if S(cols[k]) == 1]; neg = [k for k in range(K) if S(cols[k]) == -1]
            assert all(abs(S(d)) <= 1 for d in cols) and len(pos) == len(neg)
            if not pos: break
            done = False
            for a, b in itertools.product(pos, neg):
                for r in (1, 2):
                    for T in itertools.combinations(sorted(set(cols[a]) | set(cols[b])), r):
                        d = sum(z[cols[a][t]] if t in cols[a] else 0 for t in T) - sum(z[cols[b][t]] if t in cols[b] else 0 for t in T)
                        if d == 1:
                            for t in T:
                                u, v = cols[a].pop(t, None), cols[b].pop(t, None)
                                if u is not None: cols[b][t] = u
                                if v is not None: cols[a][t] = v
                            done = True; break
                    if done: break
                if done: break
            if not done:                                             # split off one +,- pair as its own block
                a, b = pos[0], neg[0]; s, t = next((s, t) for s in cols[a] for t in cols[b] if s != t and z[cols[a][s]] == 1 and z[cols[b][t]] == -1)
                blocks.append([cols[a].pop(s), cols[b].pop(t)])
        blocks += [sorted(d.values()) for d in cols if d]
    return blocks


def colour(half, z, K):
    """Equitable edge colouring of (arc, sign): linear programme for each colour in turn (integral, being a flow)."""
    left = [(a, s) for a, A in enumerate(half) for s in A]; out = {}
    for k in range(K):
        r = K - k; n = len(left); A = np.array([a for a, _ in left]); s = np.array([z[t] for _, t in left]); Aub, bub = [], []
        for m in [A == a for a in set(A)] + [s == 1, s == -1]:
            Aub += [1. * m, -1. * m]; bub += [-(-m.sum() // r), -(m.sum() // r)]
        x = linprog(np.zeros(n), A_ub=np.array(Aub), b_ub=bub, bounds=(0, 1), method='highs-ds').x; assert np.allclose(x, x.round())
        for e, v in zip(left, x):
            if v > .5: out[e] = k
        left = [e for e, v in zip(left, x) if v < .5]
    assert not left; return out


def dated(M, z, w, g0, h0, law):
    """Alice's shift is g0+(0..w-1), Bob's h0+(0..w-1), any joint law.  Returns G, and each row's error on named runs."""
    Bl = partition(z, w); P = np.zeros((2, 2)); err = np.zeros(2)
    for B in Bl:
        b = len(B); zz = z[B]; u = np.ones(b) / b ** .5; y = zz / b ** .5; F = np.exp(2j * np.pi * np.outer(range(b), range(b)) / b) / b ** .5
        lab = [{(i + s0 + d) % M: (j, d) for j, i in enumerate(B) for d in range(w)} for s0 in (g0, h0)]
        assert all(len(q) == b * w for q in lab)                     # each keeper can read its own shift and leave the block alone
        Rm = []
        for k in range(b): R = np.eye(b)[k] - u * u[k] - y * y[k]; Rm += [(R + r2 * u * u[k]) / r2, (R + r2 * y * y[k]) / r2]
        Rm = np.array(Rm); assert np.allclose(Rm.T @ Rm, np.eye(b))
        for (d1, d2), pr in np.ndenumerate(law):
            for x in (0, 1):
                for s in range(b):
                    for q in range(b):
                        amp = np.zeros(b, complex)
                        for j, i in enumerate(B):
                            ja, da = lab[0][(i + g0 + d1) % M]; jb, db = lab[1][(i + h0 + d2) % M]; assert (da, db) == (d1, d2)
                            amp[jb] += (z[i] if x else 1) / M ** .5 * F[s, j].conj() * F[q, ja].conj()
                        a = abs(Rm @ (amp * F[s] * F[q] * b)) ** 2 / 1.; P[x, 0] += pr * a[::2].sum(); P[x, 1] += pr * a[1::2].sum()
            for j, i in enumerate(B):                                # named run: S says B, Bob answers k, Alice writes k + her own shift
                a = Rm[:, j] ** 2; ks = np.repeat(range(b), 2)
                la, lb = np.array([(B[k] + g0 + d1) % M for k in ks]), np.array([(B[k] + h0 + d2) % M for k in ks])
                err += pr / M * np.array([a[la != (i + g0 + d1) % M].sum(), a[lb != (i + h0 + d2) % M].sum()])
    return P, err, Bl


def part_c():
    print("c. dated records, every balanced sign: S announces a balanced block whose slots are at least w apart")
    for M, w in ((16, 1), (16, 2), (24, 3), (32, 2)):
        z = rng.permutation(np.repeat([1., -1.], M // 2)); P, e, Bl = dated(M, z, w, 3, 7, rng.dirichlet(np.ones(w * w)).reshape(w, w))
        assert np.allclose(P.sum(1), 1); print(f"   M={M} w={w}: G={P[1,1]-P[0,1]:.6f}  errors {e.round(4)}  limit 2(2-sqrt2)(2w+2)/M = {2*(2-r2)*(2*w+2)/M:.4f}  block sizes {sorted(map(len, Bl))}")
    top = 0; cnt = 0; ex = 0
    for M, L in ((16, 2), (24, 2), (48, 3), (48, 4), (80, 5), (96, 4), (120, 10)):
        for t in range(14):
            z = rng.permutation(np.repeat([1., -1.], M // 2)) if t < 8 else np.sign(np.sin(2 * np.pi * rng.integers(1, M // 2) * np.arange(M) / M + .3) + 1e-9 * rng.normal(size=M))
            d = int(z.sum()) // 2
            if d: z[rng.choice(np.flatnonzero(z == np.sign(d)), abs(d), replace=False)] *= -1
            B = partition(z, L); assert sorted(sum(B, [])) == list(range(M))
            for b in B:
                assert z[b].sum() == 0; q = np.sort(b); assert min(np.diff(np.r_[q, q[0] + M])) >= L
            top = max(top, len(B) - 2 * L); ex = max(ex, sum(len(b) * dco(len(b)) for b in B) / L); cnt += 1
    print(f"   {cnt} random and wave-like signs, M up to 120: blocks used never exceed 2L+{top}; mean error at most {ex:.3f} L/M")


# ------------------------------------------------------------------ d
def part_d():
    import cvxpy as cp
    phi = lambda y: 2 * y - y * y if y < 1 else 1.
    print("d. one secret offset, S and Alice joint, ANY influence on S (M=2): largest G - D_rec - phi(dA+dB)")
    def state(dS):
        p = rng.uniform(.2, .8); v = rng.normal(size=(2, dS)); v *= np.sqrt([p, 1 - p])[:, None] / np.linalg.norm(v, axis=1)[:, None]; v = v.ravel(); return np.outer(v, v)
    worst = -9; N = 0; t0 = time.time(); split = 0
    while time.time() - t0 < 12:
        dS = int(rng.integers(1, 4)); n = 2 * dS; Z = np.kron(np.diag([1, -1]), np.eye(dS)); e = rng.choice([.01, .1, .3, 1.]); R0 = state(dS); R1 = (1 - e) * Z @ R0 @ Z + e * state(dS)
        Pr = [np.kron(np.diag(q), np.eye(dS)) for q in ([1, 0], [0, 1])]; T = [sum(q @ R @ q for q in Pr) for R in (R0, R1)]
        th = rng.choice([.05, .2, .4]); dB = np.sin(th) ** 2; dA = rng.choice([.5, 1, 2]) * dB; v = np.sin(2 * th)
        K = [t + v * (R - t) for t, R in zip(T, (R0, R1))]; E = [[cp.Variable((n, n), symmetric=True) for _ in range(2)] for _ in range(2)]
        c = [q >> 0 for r in E for q in r] + [sum(q for r in E for q in r) == np.eye(n)]
        c += [sum(cp.trace((Pr[1 - k] @ t @ Pr[1 - k]) @ (E[0][k] + E[1][k])) for k in range(2)) <= dA for t in T]
        G = cp.Problem(cp.Maximize(cp.trace((K[1] - K[0]) @ (E[1][0] + E[1][1]))), c).solve(solver=cp.CLARABEL)
        worst = max(worst, G - min(1, abs(np.linalg.eigvalsh(T[1] - T[0])).sum() / 2 + phi(dA + dB))); N += 1
    print(f"   {N} programmes: {worst:.5f} (must be <= 0)")
    g = lambda C, E, b: (C + E) * (1 - np.where(E / (C + E) + b < 1, 2 * (E / (C + E) + b) - (E / (C + E) + b) ** 2, 1))
    C, E, C2, E2 = rng.exponential(size=(4, 10 ** 6)) * 10 ** rng.uniform(-3, 0, (4, 10 ** 6)); b = rng.uniform(0, 1, 10 ** 6)
    print(f"   repair: |g(C,E)-g(C',E')| / (|C-C'|+|E-E'|) at most {np.max(abs(g(C,E,b)-g(C2,E2,b))/(abs(C-C2)+abs(E-E2))):.4f} (needs <= 1)")


# ------------------------------------------------------------------ e
def part_e():
    print("e. persistent offset by residues: M=30, alternating sign, moduli 3 and 5")
    M = 30; z = (-1.) ** np.arange(M); seen = {}
    for rho in range(M): seen.setdefault((rho % 3, rho % 5), []).append(rho)
    print(f"   two runs leave {set(map(len, seen.values()))} offsets out of {M}: fixed only if already known to within 15")
    for M, c in ((12, 3), (10, 5)):
        z = (-1.) ** np.arange(M); G, e, inc, tot = residues(M, c, [c - 1], z, 'pair'); print(f"   run with modulus {c}, M={M}: G={G:.6f}, error {e:.4f} = one keeper on {M//c} slots {dco(M//c):.4f}")
    for M in (8, 12, 64, 420):
        z = (-1) ** np.arange(M); H = np.repeat([1, -1], M // 2)
        ok = lambda s: [b for b in range(2, M // 2 + 1) if M % b == 0 and not any(s[t::b].sum() for t in range(b))]
        f = lambda s: (ok(s), int(np.lcm.reduce(ok(s) or [1])))
        print(f"   M={M}: usable moduli and their lcm: alternating {f(z)}, halves {f(H)}")


# ------------------------------------------------------------------ f
def test_rows(b):
    x2 = 1 / (2 * (b + 1) ** 2); T = np.ones(b) / b ** .5; out = []
    for g, s in ((0, 1), (1, -1)):                                   # guess 0 has overlap 0 with k-T
        out.append((g, 0, (.5 - x2) ** .5 * np.r_[1, s * T]))
        for l in range(b): out.append((g, l + 1, np.r_[0, np.eye(b)[l] - 1 / b] / r2 + (x2 / b) ** .5 * np.r_[s, T]))
    return out


def protocol3(h, rounds, phases):
    """One block of h+h slots.  Returns G, total probability check, and errors err[holder][label A, label B]."""
    M = 2 * h; z = np.r_[np.ones(h), -np.ones(h)]; tot = np.zeros((M, M)); err = np.zeros((2, M, M)); P = np.zeros((2, 2)); F = np.exp(2j * np.pi * np.outer(range(M), range(M)) / M) / M ** .5
    def read(a2, b2):
        nonlocal tot
        tot += np.outer(a2, b2); P[:, 0] += (a2 * b2).sum() / M        # exact reading: no error; on a packet this must never happen unless a guess is lost
    def test(a2, b2, slots, rows):
        nonlocal tot
        assert np.allclose(sum(np.outer(v, v) for *_, v in rows), np.eye(len(slots)))
        for tester in (0, 1):
            for s, q in phases(M):
                wt = .5 * M * M / len(phases(M))                     # all (s,q) are alike once the tester undoes them
                for g, k, v in rows:
                    e = np.zeros(M, complex); e[slots] = v; k = slots[k]; ph = (F[s] * F[q]) * M
                    t, c = (a2, b2) if tester == 0 else (b2, a2)
                    va, vc = t ** .5 * e * ph, c ** .5 * F[q].conj(); pa, pc = abs(va) ** 2, abs(vc) ** 2
                    p = np.outer(pa, pc) if tester == 0 else np.outer(pc, pa); p = p * wt / M; tot += p
                    err[0] += p * (np.arange(M) != k)[:, None]; err[1] += p * (np.arange(M) != k)[None]
                    for x in (0, 1): P[x, g] += wt * abs((z ** x * F[s].conj() * va * vc).sum()) ** 2 / M
    def go(a2, b2, C, D, r):
        if r == 0:
            sl = C + D; n = len(sl); u = np.ones(n) / n ** .5; y = z[sl] * u
            return test(a2, b2, sl, [(g, k, ((np.eye(n)[k] - u * u[k] - y * y[k]) + r2 * [u, y][g] * [u, y][g][k]) / r2) for g in (0, 1) for k in range(n)])
        a = len(C); t = np.clip((b2[D[0]] * a2[C[0]] / (b2[C[0]] * a2[D[0]]) / a) ** .5, 1 / a, 1); tb = 1 / (a * t); rest = (a * t - 1) / (a - 1) if a > 1 else 0
        for k in C:
            R = [c for c in C if c != k]; L = np.zeros(M); L[k] = 1; L[D] = t; L[R] = rest; A = a2 * L / (a * t)
            y = np.zeros(M); y[k] = 1; y[D] = tb; on = np.zeros(M); on[C + D] = 1
            By, Bn = b2 * y, b2 * (on - y)
            inn = np.zeros(M); inn[[k] + D] = 1; read(A * (1 - inn), By); test(A * inn, By, [k] + D, test_rows(len(D)))
            if tb > 1 - 1e-12 or rest < 1e-12: read(A, Bn); continue
            inn = np.zeros(M); inn[R + D] = 1; read(A * (1 - inn), Bn); go(A * inn, Bn, D, R, r - 1)
    lo, hi = list(range(h)), list(range(h, M))
    go(np.full(M, .5), np.ones(M), lo, hi, rounds); go(np.full(M, .5), np.ones(M), hi, lo, rounds)
    return P, tot, err


def classes(h, err):
    z = np.r_[np.ones(h), -np.ones(h)]; e = np.eye(2 * h, dtype=bool); s = z[:, None] == z[None]
    return [[E[q].mean() if q.any() else 0. for q in (e, s & ~e, ~s)] for E in err]


def part_f():
    print("f. Lemma 8 with S's own diagonal steps: least of w M / (P |psi|_1^2), must be >= 1")
    M = 6; m1 = m2 = 9
    for t in range(4000):
        a, b, s = rng.exponential(size=(3, M)) ** rng.uniform(.5, 6); Pk = (a * b * s).mean(); l1 = np.sqrt(a * b * s).sum() ** 2 / (a * b * s).sum()
        m1 = min(m1, a.mean() * (b * s).mean() * M / (Pk * l1)); m2 = min(m2, a.mean() * b.mean() * s.mean() * M / (Pk * l1))
    print(f"   S's label equal to one holder's: {m1:.3f}.  All three labels independent: {m2:.3f}, so say which")
    top = tq = 0
    for t in range(4000):
        M = int(rng.choice([4, 6, 8])); z = np.r_[np.ones(M // 2), -np.ones(M // 2)]; sc = 10 ** rng.uniform(-2, 0)
        a = cg(M) * sc; a[rng.integers(M)] = 1; q = rng.exponential(size=M) ** rng.uniform(.3, 5); rk = int(rng.integers(1, 3)); S = cg(M, rk); S = S @ S.conj().T
        if rk == 1:                                                  # certainty needs the two packets orthogonal in this branch
            d = abs(a) ** 2 * q * np.diag(S).real; q[M // 2:] *= d[:M // 2].sum() / d[M // 2:].sum()
        Q = np.kron(S, np.diag(q)); W, U = np.linalg.eigh(Q); H = (U * np.sqrt(np.clip(W, 0, None))) @ U.conj().T; D = np.arange(M) * (M + 1)
        w = [np.zeros(M * M, complex) for _ in (0, 1)]
        for x in (0, 1): w[x][D] = z ** x * a
        y = [H @ v for v in w]
        cert = abs(np.vdot(*y)) < 1e-9 * np.linalg.norm(y[0]) * np.linalg.norm(y[1])
        # orthonormal basis: directions orthogonal to packet 1, then the rest (orthogonal to packet 0 when the two are orthogonal)
        B = np.linalg.qr(np.c_[y[1], cg(M * M, M * M - 1)])[0]
        c = (H @ B).T                                                # rows c, sum c c^dagger = Q
        v = a[None] * c[:, D].conj(); p = abs(v) ** 2; k0 = abs(a).argmax(); eta = (abs(a) ** 2).sum() - abs(a[k0]) ** 2; T = Q[D, D].real.sum()
        E = (p.sum(1) - p.max(1)).sum(); bad = np.minimum(abs(v.sum(1)) ** 2, abs(v @ z) ** 2).sum()
        th = np.geomspace(.01, 10, 60)
        if cert: assert bad < 1e-9 * p.sum(); top = max(top, p.sum() / ((1 + 2 / th) * E + 5 * th * eta * T).min())
        tq = max(tq, p.sum() / ((1 + 3 / th) * E + 7 * th * eta * T + 3 * bad).min())
    print(f"   Theorem 9, one branch: left/right at most {top:.3f} with certainty; {tq:.3f} for the version with G<1 (needs <= 1)")
    import protocols as pr
    tab = {}
    for h, r in ((1, 0), (2, 0), (2, 2), (3, 0), (3, 2), (3, 4), (4, 0), (4, 2), (4, 4), (4, 6)):
        full = lambda M: [(s, q) for s in range(M) for q in range(M)] if h <= 2 else [(1, 3)]
        P, tot, err = protocol3(h, r, full); e = np.array(classes(h, err)); m = e.mean(0); tab[h, r] = m
        assert np.allclose(tot, 1) and np.allclose(P.sum(1), 1), (h, r, P)
        print(f"   Protocol 3, M={2*h} rounds={r}: G={P[0,0]-P[1,0]:.6f} equal/same/opposite: Alice {e[0].round(4)} Bob {e[1].round(4)}; mean differs from their formula by {abs(m-pr.protocol3(2*h,h,r)).max():.0e}")
    for M in (4, 6, 8):
        H = M // 2; cols = []
        def parts(n, top):
            if n == 0: yield []
            for a in range(min(n, top), 0, -1):
                for rest in parts(n - a, a): yield [a] + rest
        for p in parts(H, H):
            for rs in itertools.product(*[[r for (h, r) in tab if h == a] for a in p]):
                cols.append(sum(np.array([a / H * tab[a, r][0], a / H * (a - 1) / max(H - 1, 1) * tab[a, r][1], (a / H) ** 2 * tab[a, r][2]]) for a, r in zip(p, rs)))
        A = np.array(cols).T; n = A.shape[1]; o = linprog(np.r_[np.zeros(n), 1], A_ub=np.c_[A, -np.ones(3)], b_ub=np.zeros(3), A_eq=[np.r_[np.ones(n), 0]], b_eq=[1])
        print(f"   best public mix at M={M}, my simulation and my own linear programme: {o.fun:.4f}")


if __name__ == '__main__':
    sel = ''.join(sys.argv[1:]) or 'abcdef'
    for k in sel: t = time.time(); globals()['part_' + k](); print(f"   [{time.time()-t:.0f}s]", flush=True)
