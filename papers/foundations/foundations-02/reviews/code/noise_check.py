"""Independent check of Table 1 (n pairs, m hidden Pauli products). Written by an AI referee, sharing no code with scripts/hardware.py.
Numpy only. Each player's maximal commuting set is turned into local Cliffords plus a graph of CZs by hand.
Pauli faults are followed as bit vectors. A run is lost if any hidden product comes out differently for the two players."""
import numpy as np, sys, math
def rref_extend(rows, n, r, rng):
    """extend independent commuting (x|z) vectors to r of them, uniformly at random"""
    S = list(rows)
    while len(S) < r:
        v = rng.integers(0, 2, 2*n, dtype=np.uint8)
        # symplectic complement by solving linear system
        if S:
            A = np.array([np.r_[s[n:], s[:n]] for s in S], np.uint8)
            M = np.c_[A, (A@v) % 2].astype(np.uint8); piv = []; i = 0
            for c in range(2*n):
                k = [j for j in range(i, len(M)) if M[j, c]]
                if not k: continue
                M[[i, k[0]]] = M[[k[0], i]]
                for j in range(len(M)):
                    if j != i and M[j, c]: M[j] ^= M[i]
                piv.append(c); i += 1
                if i == len(M): break
            for j, c in enumerate(piv): v[c] ^= M[j, -1]
            assert not ((A@v) % 2).any()
        if rank(np.array(S+[v])) == len(S)+1: S.append(v)
    return np.array(S, np.uint8)
def rank(A):
    A = A.copy() % 2; r = 0
    for c in range(A.shape[1]):
        k = np.flatnonzero(A[r:, c])
        if len(k) == 0: continue
        k = k[0]+r; A[[r, k]] = A[[k, r]]
        for j in range(len(A)):
            if j != r and A[j, c]: A[j] ^= A[r]
        r += 1
        if r == len(A): break
    return r
def inv(A):
    n = len(A); M = np.c_[A, np.eye(n, dtype=np.uint8)].astype(np.uint8)
    for c in range(n):
        k = np.flatnonzero(M[c:, c])
        if len(k) == 0: return None
        k = k[0]+c; M[[c, k]] = M[[k, c]]
        for j in range(n):
            if j != c and M[j, c]: M[j] ^= M[c]
    return M[:, n:]
def graph_form(S, n, rng):
    """find H mask h with invertible X part; return h, graph adjacency G, S mask, change of basis"""
    while True:
        h = rng.integers(0, 2, n).astype(bool); X = S[:, :n].copy(); Z = S[:, n:].copy(); X[:, h], Z[:, h] = Z[:, h].copy(), X[:, h].copy()
        I = inv(X)
        if I is not None: break
    G = (I@Z) % 2; assert (G == G.T).all(); s = np.diag(G).astype(bool).copy(); G = G.copy(); np.fill_diagonal(G, 0)
    return h, G, s, X        # original generator i = sum_j X[i,j] * graph generator j
def layers(G, n, zones=None):
    E = [(i, j) for i in range(n) for j in range(i) if G[i, j]]; out = []
    while E:
        deg = np.bincount(np.array(E).ravel(), minlength=n); E.sort(key=lambda e: -deg[e[0]]-deg[e[1]]); used = set(); lay = []; rest = []
        for e in E:
            if e[0] in used or e[1] in used or (zones and len(lay) >= zones): rest.append(e)
            else: lay.append(e); used |= set(e)
        out.append(lay); E = rest
    return out
def party(S, M, n, rng, shots, fx, fz, P, joint_depth=None):
    p2, p1, pm, idle, quad = P; h, G, s, X = graph_form(S, n, rng); L = layers(G, n)
    def dep1(q, p):
        k = rng.random((shots, len(q))) < p; r = rng.integers(1, 4, (shots, len(q))); fx[:, q] ^= k & (r & 1 > 0); fz[:, q] ^= k & (r & 2 > 0)
    H = np.flatnonzero(h); fx[:, H], fz[:, H] = fz[:, H].copy(), fx[:, H].copy(); 
    fz[:, s] ^= fx[:, s]; Q = np.flatnonzero(h | s)
    if len(Q): dep1(Q, p1)
    for lay in L:
        a = np.array([e[0] for e in lay]); b = np.array([e[1] for e in lay]); fz[:, a] ^= fx[:, b]; fz[:, b] ^= fx[:, a]
        k = rng.random((shots, len(lay))) < p2; r = rng.integers(1, 16, (shots, len(lay)))
        fx[:, a] ^= k & (r & 1 > 0); fz[:, a] ^= k & (r & 2 > 0); fx[:, b] ^= k & (r & 4 > 0); fz[:, b] ^= k & (r & 8 > 0)
        if idle: dep1(np.arange(n), idle)
    if quad: fz ^= rng.random((shots, n)) < quad*len(L)**2   # coherent phase drift that isn't echoed, averaged as Z flips before the last H
    dep1(np.arange(n), p1); flips = fz ^ (rng.random((shots, n)) < pm)    # last H turns Z faults into flips
    # hidden product e = c S, S = generators; coefficients of e in graph generators
    I = np.array([solve(S, e) for e in M], np.uint8); C = (I@X) % 2
    return (flips.astype(np.uint8)@C.T.astype(np.int64)) % 2, sum(map(len, L)), len(L)
def solve(S, e):
    A = np.c_[S.T, e].astype(np.uint8); r = 0; piv = []
    for c in range(S.shape[0]):
        k = np.flatnonzero(A[r:, c]); 
        k = k[0]+r; A[[r, k]] = A[[k, r]]
        for j in range(len(A)):
            if j != r and A[j, c]: A[j] ^= A[r]
        r += 1
    assert not A[r:, -1].any(); return A[:r, -1]
def run(n, m, P, circuits=60, shots=1000, seed=0):
    rng = np.random.default_rng(seed); w = []; g = []; d = []
    for _ in range(circuits):
        M = rref_extend([], n, m, rng); x = rref_extend(M, n, n, rng); y = rref_extend(M, n, n, rng)
        k = rng.random((shots, n)) < P[0]; r = rng.integers(1, 16, (shots, n))
        ax, az, bx, bz = (k & (r & b > 0) for b in (1, 2, 4, 8))
        fa, ga, da = party(x, M, n, rng, shots, ax, az, P); fb, gb, db = party(y, M, n, rng, shots, bx, bz, P)
        w.append(1-((fa ^ fb).any(1)).mean()); g.append(ga+gb+n); d.append(max(da, db))
    return np.mean(w), np.std(w)/len(w)**.5, np.mean(g), np.mean(d)
kl = lambda w, o: w*math.log2(w/o)+(1-w)*math.log2((1-w)/(1-o))
if __name__ == "__main__":
    A = (1.25*7.9e-4, 1.5*2.5e-5, 4.8e-4, 1.5*5.7e-4, 0); B = (1.25*2e-3, 0, 4.8e-4, 0, 0)
    V = {"no noise": (0,)*5, "A": A, "B": B, "A with half the idle error": A[:3]+(A[3]/2, 0), "A without idle error": A[:3]+(0, 0),
         "A, linear idle 5e-4 plus coherent 0.7e-4*L^2 (no echo)": A[:3]+(1.5*5e-4, 1.5*.7e-4)}
    for lab, P in V.items():
        for n in ((20,) if lab not in "AB" else (16, 20, 24, 30)):
            w, se, g, d = run(n, n//2, P); print(f"{lab:55s} n={n} win {w:.3f} +- {se:.3f}  gates {g:.0f}  layers {d:.1f}", flush=True)
