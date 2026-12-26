"""Independent checks of Theorems 2 and 3 and the small cases. Written by an AI referee with its own field arithmetic."""
import itertools, numpy as np, math
IR = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011, 6: 0b1000011, 8: 0b100011011}
def mulf(k):
    def m(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            a <<= 1; b >>= 1
            if a >> k & 1: a ^= IR[k]
        return r
    return m
def field(k):
    q = 1 << k; m = mulf(k); M = np.array([[m(a, b) for b in range(q)] for a in range(q)]); rt = np.zeros(q, int); rt[M[range(q), range(q)]] = range(q)
    tr = np.arange(q); t = np.arange(q)
    for _ in range(k-1): t = M[t, t]; tr = tr ^ t
    return q, M, rt, tr
def pts(q): return [(0, 1)]+[(1, a) for a in range(q)]
# 1. quantum identity, by operators on K^2: check T(u,cw) = T(cu,w), commutation signs, transpose symmetry
for k in (1, 2, 3):
    q, M, rt, tr = field(k); V = list(itertools.product(range(q), repeat=2)); ok = True
    dot = lambda a, b: M[a[0], b[0]] ^ M[a[1], b[1]]
    T = lambda u, w: ((M[u[0], w[0]], M[u[0], w[1]]), (M[u[1], w[1]], M[u[1], w[0]]))
    s = lambda u, w: tr[M[M[u[0], u[1]], M[w[0], w[1]]]]
    add = lambda a, b: (a[0] ^ b[0], a[1] ^ b[1])
    for u in V:
        for w in V:
            a, b = T(u, w); ok &= dot(a, b) == 0
            for w2 in V: a2, b2 = T(u, w2); ok &= (s(u, w) ^ s(u, w2) ^ tr[dot(b, a2)]) == s(u, add(w, w2)); a3, b3 = T(w2, w); ok &= tr[dot(b, a3)] == 0
            for c in range(q): ok &= T(u, (M[c, w[0]], M[c, w[1]])) == T((M[c, u[0]], M[c, u[1]]), w)
    P = pts(q); bad = 0; cnt = 0
    # 2. 3x3 blocks: solve the 9 linear equations over K for 12 unknowns
    def solvable(us, ws):
        rows = []
        for i, u in enumerate(us):
            for j, w in enumerate(ws):
                r = [0]*13; r[2*i], r[2*i+1] = w; r[6+2*j], r[7+2*j] = u; r[12] = int(rt[M[M[u[0], u[1]], M[w[0], w[1]]]]); rows.append(r)
        A = np.array(rows); r = 0
        for c in range(12):
            p = [i for i in range(r, 9) if A[i, c]]
            if not p: continue
            A[[r, p[0]]] = A[[p[0], r]]; iv = int(np.flatnonzero(M[A[r, c]] == 1)[0]); A[r] = M[iv, A[r]]
            for i in range(9):
                if i != r and A[i, c]: A[i] ^= M[A[i, c], A[r]]
            r += 1
            if r == 9: break
        return not A[r:, 12].any()
    for us in itertools.combinations(P, 3):
        for ws in itertools.combinations(P, 3): cnt += 1; bad += solvable(us, ws)
    print(f"q={q}: operator identities {ok}; winnable 3x3 blocks {bad} of {cnt}")
# 3. counting bound in whole numbers
for N in (3, 5, 9, 17):
    lim = 2*math.comb(N, 3); best = 0
    d = [2]*N
    while True:
        i = min(range(N), key=lambda j: d[j]); d[i] += 1
        if d[i] > N or sum(math.comb(x, 3) for x in d) > lim: d[i] -= 1; break
    print(f"N={N}: counting allows {sum(d)}/{N*N}; box gives {2**(1/3)*N**(-1/3)+2/N:.3f}")
# 4. Theorem 3 strategy, by solving the original rule row by row. L = K[t]/(t^2+t+d)
for k in (2, 4):
    q, M, rt, tr = field(k); r = 1 << k//2; d = next(d for d in range(q) if all(M[x, x] ^ x ^ d for x in range(q)))
    L = lambda a, b: (M[a[0], b[0]] ^ M[d, M[a[1], b[1]]], M[a[0], b[1]] ^ M[a[1], b[0]] ^ M[a[1], b[1]])
    def pw(a, e):
        o = (1, 0)
        for _ in range(e): o = L(o, a)
        return o
    V = list(itertools.product(range(q), repeat=2)); U = [u for u in V if u != (0, 0) and pw(u, q+1) == (1, 0)]; assert len(U) == q+1
    best = 0
    for c in V[1:] if k == 2 else V[1:120]:
        F = [L(c, pw(u, q+1-r)) for u in U]; G = [L(pw(c, r), pw(w, r)) for w in U]
        rows = [sum((L(F[i], w)[1] ^ L(G[j], u)[1]) == 1 for j, w in enumerate(U)) for i, u in enumerate(U)]; assert len(set(rows)) == 1; best = max(best, sum(rows))
    print(f"q={q}: Theorem 3 strategy wins {best}/{(q+1)**2}, promised {(r+1)*(q+1)}")
