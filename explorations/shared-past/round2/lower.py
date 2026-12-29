"""Numerical sanity checks for LOWER.md. Checks only; the proofs are in the text.

1. Lemma 2 (two spread-out records are needed) on random labelled decompositions.
2. Lemma 1 (the balance forces the errors to carry the packet) on random leaves.
3. The block protocol as a list of rank-one leaves: completeness, perfect test,
   e and u, and Theorem B's product.
4. Interpolating one measurement by a random walk keeps the node average.
Run: OPENBLAS_NUM_THREADS=1 python lower.py   (a few seconds)
"""
import numpy as np
rng = np.random.default_rng(262)


def cvec(*s):
    return rng.normal(size=s) + 1j * rng.normal(size=s)


def lemma2(trials=3000):
    worst = 0
    for _ in range(trials):
        n = rng.integers(2, 9)
        cuts = []
        for _ in range(2):
            m = rng.integers(1, 7)
            a = cvec(m, n) * 10 ** rng.uniform(-2, 0.5, (m, n))
            lab = rng.integers(-1, n, m)          # -1: no label kept
            for r in range(m):
                if lab[r] >= 0:
                    a[r, lab[r]] *= 10 ** rng.uniform(0, 2)
            loss = sum(np.sum(abs(a[r]) ** 2) - (abs(a[r, lab[r]]) ** 2 if lab[r] >= 0 else 0)
                       for r in range(m))
            cuts.append((a, loss))
        (a, la), (b, lb) = cuts
        g = rng.choice([-1, 1], n)
        x = np.sum(abs(np.einsum('k,lk,mk->lm', g, a, b)) ** 2)
        w = np.sum(np.sum(abs(a) ** 2, 0) * np.sum(abs(b) ** 2, 0))
        worst = max(worst, x / (3 * (w + la * lb)))
    return worst


def lemma1(trials=3000):
    ok = 1e9
    for _ in range(trials):
        M = 2 * rng.integers(1, 6)
        z = rng.permutation([1, -1] * (M // 2))
        r = cvec(M) * 10 ** rng.uniform(-2, 0, M)
        g = np.ones(M) if rng.random() < .5 else z
        r = r - g * (g @ r) / M                   # perfect test: orthogonal to g
        i = rng.integers(M)
        t = r.copy(); t[i] = 0
        ok = min(ok, (abs(t.sum()) ** 2 + abs(z @ t) ** 2) / abs(r[i]) ** 2)
    return ok


def block_leaves(M, s):
    """A and B announce blocks; if equal, A uses the Fourier basis and B projects
    on the two possible packets (labelled by a slot) or their complement."""
    z = np.tile([1, -1], M // 2)
    out = []
    I = np.eye(M)
    for p in range(0, M, s):
        for q in range(0, M, s):
            if p != q:
                out += [(I[i], I[j], i, j) for i in range(p, p + s) for j in range(q, q + s)]
                continue
            for t in range(s):
                f = np.zeros(M, complex)
                f[p:p + s] = np.exp(2j * np.pi * t * np.arange(s) / s) / np.sqrt(s)
                # B, given f, must separate conj(f) from conj(z f).  In the span of the
                # rest it reads labels as well as it can: vectors x_i = P e_i.
                S = np.stack([f.conj(), (z * f).conj()], 1)
                T = np.diag((np.arange(M) >= p) & (np.arange(M) < p + s)).astype(complex)
                for sign in (0, 1):               # E_sign annihilates packet `sign`
                    # split the block space: v_sign' plus half of the common complement
                    keep = S[:, 1 - sign]
                    comp = T - S @ S.conj().T
                    E = np.outer(keep, keep.conj()) + comp / 2
                    ev, U = np.linalg.eigh(E)
                    root = (U * np.sqrt(np.clip(ev, 0, None))) @ U.conj().T
                    for i in range(p, p + s):
                        # square-root measurement of E into label vectors
                        out.append((f, root[:, i], i, i))
    return z, out


def score(M, z, leaves):
    tot = np.zeros((M, M)); e = u = bad = 0
    for a, b, i, j in leaves:
        pr = np.outer(abs(a) ** 2, abs(b) ** 2)
        tot += pr
        err = pr.copy(); err[i, j] = 0
        e += np.trace(err); u += err.sum() - np.trace(err)
        r = a.conj() * b.conj()
        bad += min(abs(r.sum()) ** 2, abs(z @ r) ** 2)
    return e / M, u / M / (M - 1), bad / M, abs(tot - 1).max()


def walk(steps=400, grid=20):
    """Mass of N(s)=2(sP1+(1-s)P2) left inside after `steps`, and the averages."""
    m = np.zeros(grid + 1); m[grid // 2] = 1
    for _ in range(steps * 10):
        n = np.zeros_like(m); n[0], n[-1] = m[0], m[-1]
        n[:-2] += m[1:-1] / 2; n[2:] += m[1:-1] / 2
        m = n
    return m[0] * 2, m[-1] * 2, m[1:-1].sum()


if __name__ == '__main__':
    print('Lemma 2: largest X/[3(w+L_A L_B)] =', round(lemma2(), 4), '(must be <= 1)')
    print('Lemma 1: smallest ratio =', round(lemma1(), 4), '(must be >= 1)')
    print('  M   s      e        u     test err  completeness   M*e*u')
    for M, s in [(4, 2), (4, 4), (8, 2), (8, 4), (8, 8), (16, 4), (16, 8), (24, 6), (36, 6), (36, 12)]:
        z, L = block_leaves(M, s)
        e, u, t, c = score(M, z, L)
        print(f'{M:3d} {s:3d} {e:8.4f} {u:8.4f} {t:9.1e} {c:9.1e} {M*e*u:12.4f}')
        assert t < 1e-12 and c < 1e-9
    print('walk: weights of P1, P2, unfinished =', [round(float(x), 6) for x in walk()])
