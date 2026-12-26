"""The magic square over F_q, q = 2^k. Alice gets x, Bob gets y, independent points of the projective line over F_q.
Win iff a_u.w + b_w.u = sqrt(u1 u2 w1 w2). Checks: (1) quantum players always win, from actual Pauli matrices;
(2) no 3x3 set of questions can be won classically; (3) best classical values found by search."""
import numpy as np, itertools, sys, math
POLY = {1: 3, 2: 7, 3: 11, 4: 19, 5: 37, 6: 67, 7: 131}
class F:
    def __init__(s, k):
        s.k, s.q = k, 1 << k; q = s.q; s.M = np.zeros((q, q), dtype=np.int64)
        for a in range(q):
            for b in range(q):
                r = 0; x = a
                for i in range(k):
                    if b >> i & 1: r ^= x
                    x <<= 1
                    if x >> k & 1: x ^= POLY[k]
                s.M[a, b] = r
        s.sq = np.array([s.M[a, a] for a in range(q)]); s.rt = np.argsort(s.sq); s.inv = np.array([0]+[int(np.where(s.M[a] == 1)[0][0]) for a in range(1, q)])
        tr = np.zeros(q, dtype=int); t = np.arange(q)
        for _ in range(k): tr ^= t; t = s.sq[t]
        s.tr = tr
        s.pts = [(1, x) for x in range(q)]+[(0, 1)]
def quantum(k):
    """n = 2k pairs. Build the Pauli X^a Z^b with (a,b) = u tensor w and check the claimed signs of the two assignments."""
    f = F(k); q, M, tr = f.q, f.M, f.tr
    # (a,b) in (K^2)^2, pairing Tr(a.b). P_{(a,b)} P_{(a',b')} = (-1)^{Tr(b.a')} P_{sum}
    def vec(u, w): return (M[u[0], w[0]], M[u[0], w[1]], M[u[1], w[1]], M[u[1], w[0]])
    def coc(A, B): return tr[M[A[2], B[0]]] ^ tr[M[A[3], B[1]]]
    ok = True; W = list(itertools.product(range(q), repeat=2))
    for u in f.pts:           # Alice's set u tensor W: commuting, squares to +1, sign function Tr(u1u2w1w2) is a valid assignment
        c = M[u[0], u[1]]; g = lambda w: tr[M[c, M[w[0], w[1]]]]
        for w in W:
            ok &= coc(vec(u, w), vec(u, w)) == 0
            for z in W[:64]: ok &= coc(vec(u, w), vec(u, z)) == (g(w) ^ g(z) ^ g((w[0]^z[0], w[1]^z[1])))
    for w in f.pts:           # Bob's set U tensor w: the zero function is a valid assignment
        for u in W:
            for z in W[:64]: ok &= coc(vec(u, w), vec(z, w)) == 0
    return ok
def target(f): 
    P = f.pts; return np.array([[f.rt[f.M[f.M[u[0], u[1]], f.M[w[0], w[1]]]] for w in P] for u in P])
def k33(f):
    """a 3x3 set is winnable iff the combination killing both line families vanishes on the target"""
    q, M = f.q, f.M; bad = 0; tot = 0
    def coef(p):        # l1 p1 + l2 p2 + l3 p3 = 0
        d = lambda a, b: M[a[0], b[1]] ^ M[a[1], b[0]]
        return d(p[1], p[2]), d(p[0], p[2]), d(p[0], p[1])
    r = lambda p: int(np.bitwise_xor.reduce([M[c, f.rt[M[v[0], v[1]]]] for c, v in zip(coef(p), p)]))
    for p in itertools.combinations(f.pts, 3): tot += 1; bad += r(p) == 0
    return bad, tot
def search(k, tries, rng, init=None):
    f = F(k); q, M = f.q, f.M; P = np.array(f.pts); T = target(f); N = q+1; best = 0
    lines = np.array([(c, d) for c in range(q) for d in range(q)])
    val = M[lines[:, 0][:, None], P[:, 0][None]] ^ M[lines[:, 1][:, None], P[:, 1][None]]      # [line, point]
    for t in range(tries):
        a = val[rng.integers(0, q*q, N)]           # Alice's answer at u as a function of w: [u, w]
        cur = 0
        while True:
            need = T ^ a                           # Bob at w must match need[:, w]
            sc = np.stack([(val == need[:, j][None]).sum(1)+rng.random(q*q)*.5 for j in range(N)]); bl = sc.argmax(1); b = val[bl].T  # [u, w]
            need = T ^ b; sc = np.stack([(val == need[i][None]).sum(1)+rng.random(q*q)*.5 for i in range(N)]); al = sc.argmax(1); a = val[al]
            v = (a ^ b == T).sum()
            if v <= cur: break
            cur = v
        best = max(best, cur)
    return best, N*N
def kst(N):
    """most good pairs allowed by sum C(d,3) <= 2 C(N,3), in whole numbers"""
    e = 0
    while True:
        d, r = divmod(e+1, N)
        if (N-r)*math.comb(d, 3)+r*math.comb(d+1, 3) > 2*math.comb(N, 3) or e+1 > N*N: return e
        e += 1
if __name__ == "__main__":
    print("Pauli signs as claimed:", {k: bool(quantum(k)) for k in (1, 2, 3)})
    print("winnable 3x3 sets (bad, total) per side:", {k: k33(F(k)) for k in (1, 2, 3, 4)})
    rng = np.random.default_rng(1)
    for k, t in ((1, 50), (2, 3000), (3, 1500), (4, 300), (5, 20)):
        b, N2 = search(k, t, rng); q = 2**k; B = kst(q+1)
        print(f"q={q:3d} pairs={2*k}: best {b}/{N2} = {b/N2:.4f}, times q = {b/N2*q:.2f}. Proved limit {B}/{N2} = {B/N2:.4f}, so at least {-math.log2(B/N2):.3f} bits, {-math.log2(B/N2)/(2*k):.4f} per pair")
    f = lambda k: 2**(1/3)*(2**k+1)**(-1/3)+2/(2**k+1)
    for k in (10, 15, 20, 30, 60): print(f"pairs={2*k}: classical at most {f(k):.3e}, {-math.log2(f(k)):.2f} bits")
    print("pairs for 1e-5:", 2*next(k for k in range(1, 99) if f(k) <= 1e-5))
