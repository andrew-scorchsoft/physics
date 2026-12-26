"""Is there an independent local SU(8)-singlet six-point vertex?  Exact arithmetic mod a prime.

An SU(8)-singlet NMHV superamplitude is one binary form P of degree 8 at each kinematic
point:  A(h- on i,j,k; h+ on the rest) = P(l_ijk), where l_ijk in C^2 has components
    <ij>m_k + <jk>m_i + <ki>m_j,   m running over the two solutions of sum_i m_i |i] = 0
modulo the angle spinors.  So 20 graviton amplitudes sit in a 9-dimensional space: 11
linear conditions per point.  We feed in every local, Bose-symmetric polynomial for
A(---+++) of a given mass dimension and count those that satisfy all conditions.
"""
import itertools, random, sys
p = 2147483629
rnd = random.Random(5)
inv = lambda a: pow(a % p, p-2, p)

def rref(M, ncol):
    M = [r[:] for r in M]; piv = []; r = 0
    for c in range(ncol):
        k = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if k is None: continue
        M[r], M[k] = M[k], M[r]
        iv = inv(M[r][c]); M[r] = [x*iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(x-f*y) % p for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv

def null(M, ncol):
    R, piv = rref(M, ncol); out = []
    for f in (c for c in range(ncol) if c not in piv):
        v = [0]*ncol; v[f] = 1
        for row, c in zip(R, piv): v[c] = -row[f] % p
        out.append(v)
    return out

def kin(n):
    L = [[rnd.randrange(1, p) for _ in range(2)] for _ in range(n)]
    T = [[rnd.randrange(1, p) for _ in range(2)] for _ in range(n-2)]
    d = lambda a, b: (a[0]*b[1]-a[1]*b[0]) % p
    D = inv(d(L[n-2], L[n-1]))      # last two |i] from momentum conservation
    a = [-sum(d(L[i], L[n-1])*T[i][c] for i in range(n-2))*D % p for c in (0, 1)]
    b = [-sum(d(L[n-2], L[i])*T[i][c] for i in range(n-2))*D % p for c in (0, 1)]
    T += [a, b]
    ang = [[d(x, y) for y in L] for x in L]; sq = [[d(x, y) for y in T] for x in T]
    assert all(sum(L[i][u]*T[i][c] for i in range(n)) % p == 0 for u in (0, 1) for c in (0, 1))
    return L, T, ang, sq

def graphs(deg):
    """Products of brackets with given spinor counts; crossing-free on a circle (a basis)."""
    n = len(deg); pairs = list(itertools.combinations(range(n), 2)); out = []
    cross = lambda x, y: x[0] < y[0] < x[1] < y[1] or y[0] < x[0] < y[1] < x[1]
    def rec(k, d, cur):
        if k == len(pairs):
            if not any(d): out.append(tuple(cur))
            return
        i, j = pairs[k]
        for m in range(min(d[i], d[j])+1):
            if m and any(cross((i, j), q) for q, _ in cur): break
            e = list(d); e[i] -= m; e[j] -= m
            rec(k+1, e, cur+[((i, j), m)] if m else cur)
    rec(0, list(deg), []); return out

def ansatz(dim):
    """Monomials for A(1-2-3-4+5+6+): each minus leg has 4 more angle than square spinors."""
    extra = dim-12                     # number of extra (angle, square) spinor pairs
    out = []
    for x in itertools.product(range(extra+1), repeat=6):
        if sum(x) != extra: continue
        for g in graphs([x[i]+(4 if i < 3 else 0) for i in range(6)]):
            for h in graphs([x[i]+(0 if i < 3 else 4) for i in range(6)]): out.append((g, h))
    return out

def ev(mon, order, ang, sq):
    v = 1
    for (i, j), m in mon[0]: v = v*pow(ang[order[i]][order[j]], m, p) % p
    for (i, j), m in mon[1]: v = v*pow(sq[order[i]][order[j]], m, p) % p
    return v

SYM = [a+tuple(3+x for x in b) for a in itertools.permutations(range(3)) for b in itertools.permutations(range(3))]
SUB = list(itertools.combinations(range(6), 3))

def relations(L, T, ang):
    """11 x 20 matrix: conditions for a 20-vector to be P(l_ijk)."""
    m = null([[T[i][c] for i in range(6)] for c in (0, 1)], 6)           # 4 solutions
    trip = [[(ang[i][j]*v[k]+ang[j][k]*v[i]+ang[k][i]*v[j]) % p for i, j, k in SUB] for v in m]
    R, piv = rref(trip, 20)                                               # 2 survive
    assert len(R) == 2
    V = [[pow(R[0][s], 8-a, p)*pow(R[1][s], a, p) % p for s in range(20)] for a in range(9)]
    N = null(V, 20); assert len(N) == 11
    return N

def count(dim, verbose=True):
    mons = ansatz(dim)
    if not mons: return 0, 0
    def symvals(order, ang, sq):
        return [sum(ev(m, [order[g] for g in s], ang, sq) for s in SYM) % p for m in mons]
    # independent symmetrised polynomials, found by evaluation
    need = min(len(mons), 12+2*max(1, len(mons)//36)*3)
    rows = []
    for _ in range(need):
        L, T, ang, sq = kin(6); rows.append(symvals(range(6), ang, sq))
    _, piv = rref(rows, len(mons)); mons = [mons[c] for c in piv]
    assert len(piv) < need or need == len(rows[0]), "need more points"
    eqs = []
    for _ in range(3+len(piv)//8):
        L, T, ang, sq = kin(6); N = relations(L, T, ang)
        vals = [symvals(list(S)+[x for x in range(6) if x not in S], ang, sq) for S in SUB]
        for r in N: eqs.append([sum(r[s]*vals[s][c] for s in range(20)) % p for c in range(len(mons))])
    return len(mons), len(null(eqs, len(mons)))

def planted():
    """The test must accept a genuine superamplitude and reject a one-entry corruption."""
    L, T, ang, sq = kin(6)
    m = null([[T[i][c] for i in range(6)] for c in (0, 1)], 6)
    co = [[rnd.randrange(p) for _ in m] for _ in range(8)]                # product of 8 forms,
    vec = [0]*20                                                          # symmetrised copies
    for s, (i, j, k) in enumerate(SUB):
        v = 1
        for q in co:
            w = [sum(a*b[x] for a, b in zip(q, m)) % p for x in range(6)]
            v = v*(ang[i][j]*w[k]+ang[j][k]*w[i]+ang[k][i]*w[j]) % p
        vec[s] = v
    N = relations(L, T, ang); bad = vec[:]; bad[7] += 1
    z = lambda u: all(sum(a*b for a, b in zip(r, u)) % p == 0 for r in N)
    return z(vec), z(bad)

def count5(dim):
    """Five points, MHV sector: A(h- on i,j) must equal <ij>^8 G with one G for all ten pairs."""
    ex = dim-10; mons = []             # smallest case: 8 angle and 12 square spinors
    for x in itertools.product(range(ex+1), repeat=5):
        if sum(x) != ex: continue
        for g in graphs([x[i]+(4 if i < 2 else 0) for i in range(5)]):
            for h in graphs([x[i]+(0 if i < 2 else 4) for i in range(5)]): mons.append((g, h))
    if not mons: return 0, 0
    sym = [a+tuple(2+x for x in b) for a in itertools.permutations(range(2)) for b in itertools.permutations(range(3))]
    pairs = list(itertools.combinations(range(5), 2))
    val = lambda o, a, q: [sum(ev(m, [o[g] for g in s], a, q) for s in sym) % p for m in mons]
    rows = []
    for _ in range(12+len(mons)//4):
        _, _, a, q = kin(5); rows.append(val(range(5), a, q))
    _, piv = rref(rows, len(mons)); mons = [mons[c] for c in piv]
    eqs = []
    for _ in range(3+len(piv)//4):
        _, _, a, q = kin(5)
        G = [[v*inv(pow(a[i][j], 8, p)) % p for v in val([i, j]+[x for x in range(5) if x not in (i, j)], a, q)] for i, j in pairs]
        eqs += [[(u-w) % p for u, w in zip(r, G[0])] for r in G[1:]]
    return len(mons), len(null(eqs, len(mons)))

def main(dims=(8, 10, 12, 14, 16)):
    ok = planted() == (True, False)
    print("planted superamplitude accepted, corrupted copy rejected:", ok)
    want = {8: 0, 10: 0, 12: 0, 14: 0, 16: 2}
    for d in dims:
        a, s = count(d)
        print("mass dimension %2d: %2d Bose-symmetric polynomials, %d supersymmetric (published: %d)" % (d, a, s, want[d]))
        ok &= s == want[d]
    for d in (10, 12, 14):
        a, s = count5(d)
        print("five points, mass dimension %2d: %2d polynomials, %d supersymmetric (published: 0)" % (d, a, s))
        ok &= s == 0
    return ok

if __name__ == "__main__":
    print("PASS" if main() else "FAIL")
