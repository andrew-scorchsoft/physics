"""Messages-only protocols for the original-latch audit (MESSAGES.md).

Every protocol is run as a tree of local Kraus operators. Each local step is
checked for completeness, every configuration (i_S,i_A,i_B) is audited, and the
gap is computed from the packet amplitudes. Takes about a minute.
"""
import itertools
import numpy as np
from scipy.spatial import ConvexHull

S, A, B = 0, 1, 2


def d_co(G, s):
    return 1 - ((s - 2 + np.sqrt(1 + G) + np.sqrt(1 - G)) / s) ** 2


class Run:
    """Accumulates leaves of a protocol tree."""

    def __init__(self, M):
        self.M, self.z = M, np.r_[np.ones(M // 2), -np.ones(M // 2)]
        self.p = np.zeros((2, 2))
        self.tot = np.zeros((M,) * 3)
        self.err = np.zeros((2,) + (M,) * 3)

    def step(self, ops, who, kraus):
        """who applies a complete local instrument; yields (index, new ops)."""
        assert np.allclose(sum(k.conj().T @ k for k in kraus), np.eye(self.M))
        for r, k in enumerate(kraus):
            new = list(ops)
            new[who] = k @ ops[who]
            yield r, new

    def leaf(self, w, ops, kA, kB):
        n = [np.sum(abs(o) ** 2, axis=0) for o in ops]
        pr = w * np.einsum('i,j,k->ijk', *n)
        if pr.max() < 1e-15:
            return
        self.tot += pr
        self.err[0] += pr * (np.arange(self.M) != kA)[None, :, None]
        self.err[1] += pr * (np.arange(self.M) != kB)[None, None, :]
        q = []
        for x in (0, 1):
            t = np.einsum('i,ai,bi,ci->abc', self.z ** x / np.sqrt(self.M), *ops)
            q.append(w * np.sum(abs(t) ** 2))
        g = 0 if q[0] >= q[1] else 1          # a fixed function of the transcript
        self.p[0, g] += q[0]
        self.p[1, g] += q[1]

    def read(self, w, ops):
        """Both holders simply read their labels."""
        P = [np.eye(self.M)[[i]] for i in range(self.M)]
        for i, o in self.step(ops, A, P):
            if np.sum(abs(o[A]) ** 2) > 1e-15:
                for j, o2 in self.step(o, B, P):
                    self.leaf(w, o2, i, j)

    def result(self):
        assert np.allclose(self.tot, 1) and np.allclose(self.p.sum(1), 1)
        eq = max(self.err[h][s, i, i] for h in (0, 1) for s in range(self.M) for i in range(self.M))
        return self.p[0, 0] - self.p[1, 0], self.err.max(), eq


def fourier(M):
    f = np.exp(2j * np.pi * np.outer(range(M), range(M)) / M) / np.sqrt(M)
    return [f[[r]] for r in range(M)]


def partitions(M, s):
    """Uniform balanced partitions into blocks of size s, with ordered pairing."""
    h = s // 2

    def sets(L):
        if not L:
            yield []
            return
        for c in itertools.combinations(L[1:], h - 1):
            for t in sets([x for x in L[1:] if x not in c]):
                yield [(L[0],) + c] + t
    for P in sets(list(range(M // 2))):
        for Q in sets(list(range(M // 2, M))):
            for q in itertools.permutations(Q):
                yield [list(a + b) for a, b in zip(P, q)]


def proj(M, idx):
    return np.diag(np.isin(np.arange(M), idx).astype(float))


def embed(M, idx, vecs):
    """Rank-one rows on a block, plus reading of labels outside it."""
    out = []
    for v in vecs:
        r = np.zeros((1, M), complex)
        r[0, idx] = v
        out.append(r)
    return out + [np.eye(M)[[i]] for i in range(M) if i not in idx]


def same_block(run, ops, part, w):
    """Both holders announce their block. Unequal: read. Equal: yield."""
    Pi = [proj(run.M, b) for b in part]
    for a, o in run.step(ops, A, Pi):
        for b, o2 in run.step(o, B, Pi):
            if a != b:
                run.read(w, o2)
            else:
                yield part[a], o2


def ask_protocol(M, y):
    """Protocol 1: random pairs, a tilt, one yes/no question, then erase."""
    run = Run(M)
    parts = list(partitions(M, 2))
    for part in parts:
        w = 1 / len(parts)
        for pair, ops in same_block(run, [np.eye(M, dtype=complex)] * 3, part, w):
            out = proj(M, [i for i in range(M) if i not in pair])
            tilt = []
            for k, l in (pair, pair[::-1]):
                K = np.zeros((M, M)); K[k, k] = 1; K[l, l] = np.sqrt(y)
                tilt.append(K / np.sqrt(1 + y))
            for r, o in run.step(ops, A, tilt + [out]):
                if r == 2:
                    continue                    # zero weight: A is in the pair
                k, l = (pair, pair[::-1])[r]
                yes = np.zeros((M, M)); yes[k, k] = 1; yes[l, l] = np.sqrt(y)
                no = np.zeros((M, M)); no[l, l] = np.sqrt(1 - y)
                for ans, o2 in run.step(o, B, [yes, no, out]):
                    if ans == 2:
                        continue
                    if ans == 1:
                        run.read(w, o2)
                        continue
                    for a, o3 in run.step(o2, S, fourier(M)):
                        had = [np.array([1, e]) / np.sqrt(2) for e in (1, -1)]
                        for b, o4 in run.step(o3, A, embed(M, [k, l], had)):
                            if b > 1:
                                continue
                            ph = o4[S][0, l] / o4[S][0, k]
                            ph = np.conj(ph / abs(ph))
                            h2 = [np.array([1, e * ph]) / np.sqrt(2) for e in (1, -1)]
                            for c, o5 in run.step(o4, B, embed(M, [k, l], h2)):
                                if c < 2:
                                    run.leaf(w, o5, k, k)
    return run.result()


def block_protocol(M, s, G):
    """Protocol 2: random blocks of size s, full test inside, copy the answer."""
    run = Run(M)
    zb = np.r_[np.ones(s // 2), -np.ones(s // 2)]
    chi = np.array([np.ones(s), zb]) / np.sqrt(s)
    R = np.eye(s) - chi.T @ chi
    p, m = np.sqrt(1 + G), np.sqrt(1 - G)
    psi = [(R[:, k] + ww[0] * chi[0] * chi[0, k] + ww[1] * chi[1] * chi[1, k]) / np.sqrt(2)
           for ww in ((p, m), (m, p)) for k in range(s)]
    parts = list(partitions(M, s))
    for part in parts:
        for tester, copier in ((A, B), (B, A)):
            w = 1 / len(parts) / 2
            for blk, ops in same_block(run, [np.eye(M, dtype=complex)] * 3, part, w):
                f = np.exp(2j * np.pi * np.outer(range(s), range(s)) / s) / np.sqrt(s)
                for a, o in run.step(ops, S, fourier(M)):
                    for b, o2 in run.step(o, copier, embed(M, blk, f)):
                        if b >= s:
                            continue
                        ph = o2[S][0, blk] * o2[copier][0, blk]
                        ph = np.conj(ph / abs(ph))
                        for c, o3 in run.step(o2, tester, embed(M, blk, [v * ph for v in psi])):
                            if c < 2 * s:
                                run.leaf(w, o3, blk[c % s], blk[c % s])
    return run.result()


# ---- all LOCC trees on one pair, by separately concave envelopes -------------

def grid(tails, fr):
    P = []
    for p in sorted(set(tails) | {1 - t for t in tails}):
        X = 2 * np.sqrt(max(p * (1 - p), 0))
        P += [(2 * p - 1, f * X, f == 1.) for f in (fr if X > 0 else [1.])]
    return np.array(P, float)


def envelope(P, v):
    pts = np.vstack([np.c_[P[:, 0], P[:, 1], v], np.c_[P[:, 0], -P[:, 1], v],
                     [[0, 0, v.min() - 50]]])
    e = ConvexHull(pts, qhull_options='QJ Pp').equations
    e = e[e[:, 2] > 1e-7]
    pl = -(e[:, 3:] + e[:, :1] * P[:, 0] + e[:, 1:2] * P[:, 1]) / e[:, 2:3]
    return np.maximum(v, pl.min(0))


def pair_value(P, lE, lU, tol=1e-5):
    """max of G - lE*E - lU*U over LOCC trees whose nodes lie on the grid."""
    x, p = P[:, 1], np.stack([(1 + P[:, 0]) / 2, (1 - P[:, 0]) / 2])
    cost = np.min([sum((lE if i == j else lU) * np.outer(p[i], p[j]) * ((a != i) + (b != j))
                       for i in (0, 1) for j in (0, 1)) for a in (0, 1) for b in (0, 1)], axis=0)
    V = np.outer(x, x) - cost
    V[P[:, 2] == 0] = -100
    V[:, P[:, 2] == 0] = -100
    c = np.where((abs(P[:, 0]) < 1e-12) & (x == 0))[0][0]
    for _ in range(60):
        W = np.array([envelope(P, V[:, j]) for j in range(len(P))]).T
        W = np.maximum(W, W.T)
        if abs(W - V).max() < tol:
            break
        V = W
    return W[c, c]


if __name__ == "__main__":
    F2 = lambda d: 4 * d * (1 - d)
    print("Protocol 1 (ask before erasing): G, worst error over all configurations, equal-label error")
    for M, y in [(2, .2), (4, 1 / 9), (4, .5), (6, 1 / 3), (6, .1), (8, .25), (8, .05)]:
        G, d, e = ask_protocol(M, y)
        want = (2 * y / (1 + y), max(y * y, 2 * y / M) / (1 + y), y * y / (1 + y))
        assert np.allclose((G, d, e), want)
        print(f"  M={M} y={y:.4f}: G={G:.5f} delta={d:.5f} equal={e:.5f}  G/delta={G/d:.3f}"
              f"  4d(1-d)={F2(d):.5f}  cap={M/2*F2(d):.4f}")
        assert G <= M / 2 * F2(d) + 1e-12
    print("Protocol 2 (random blocks): G, worst error, equal-label error, stated bound")
    for M, s, G0 in [(4, 2, .3), (4, 4, 1.), (6, 2, 1.), (8, 2, .4), (8, 4, 1.), (8, 4, .5)]:
        G, d, e = block_protocol(M, s, G0)
        bound = max(d_co(G0, s), s / (2 * M) * (1 + d_co(G0, s)))
        assert abs(G - G0) < 1e-9 and d <= bound + 1e-9 and abs(e - d_co(G0, s)) < 1e-9
        print(f"  M={M} s={s}: G={G:.4f} delta={d:.5f} equal={e:.5f} bound={bound:.5f}")
    print("Protocol 2, formula only, G=1, best s dividing M")
    for M in (64, 256, 1024, 4096, 2 ** 20):
        d, s = min((max(d_co(1, s), s / (2 * M) * (1 + d_co(1, s))), s)
                   for s in range(2, M + 1, 2) if M % s == 0)
        print(f"  M={M}: s={s} delta<={d:.5f}  delta*sqrt(M)={d*M**.5:.3f}")
    print("All trees on random pairs, grid search (E = equal-label, U = unequal-label error in the pair)")
    P = grid([0, .001, .003, .006, .012, .02, .032, .05, .075, .11, .16, .22, .3, .4, .5],
             [0, .25, .5, .75, .9, 1.])
    print(f"  control lE=lU=1: {pair_value(P, 1, 1):.4f} (exact 0.25)")
    for lE, lU in [(5, 1.), (5, 1.4), (5, 1.7)]:
        print(f"  lE={lE} lU={lU}: {pair_value(P, lE, lU):.5f}, "
              f"law G=2U, E=U^2 gives {(2-lU)**2/4/lE:.5f}")
    d = .05
    best = min((pair_value(P, a, b) + a * d + b * 2 * d, a, b)
               for a in (1.3, 1.5, 1.6, 1.7, 1.8, 2.) for b in (1.4, 1.5, 1.6, 1.7, 1.8))
    print(f"  M=4, delta=0.05: G about {best[0]:.4f} at multipliers {best[1:]}"
          f" (4d(1-d)={F2(d):.3f}, limit for random pairs {F2(1.5*d):.4f}, LOCC cap {2*F2(d):.3f})")
