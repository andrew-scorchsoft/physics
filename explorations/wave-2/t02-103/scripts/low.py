"""Five points at lower orders with twelve supercharges: is the F^4 number the same in f_adj and f_alt?"""
from five import *
def fv(K, kind, x, y):
    if kind == 'alt': return [0]*(K+1)+[(pow(x, K-q, P)*pow(y, q, P)+(pow(x, q, P)*pow(y, K-q, P) if 2*q != K else 0)) % P for q in range(K//2+1)]
    if kind == 'adj_bc': x, y = y, x
    return [pow(x, K-q, P)*pow(y, q, P) % P for q in range(K+1)]+[0]*(K//2+1)
def hb(k, M, K, num=False):
    i, j = M; s5 = [k.s(1,2), k.s(2,3), k.s(3,4), k.s(4,5), k.s(1,5)]; e = k.eps(1,2,3,4)
    d = 1 if num else inv(k.a(i, j)); lead = 0 if num else 1
    out = [lead*x % P for x in monos(s5, K+2)+[e*x % P for x in monos(s5, K)]]
    m = monos(s5, K+1)+([e*x % P for x in monos(s5, K-1)] if K else [])
    oth = [l for l in range(1, 6) if l not in M]
    for a, b in ((x, y) for x in oth for y in oth if x < y):
        q = k.a(i, a)*k.b(a, b) % P*k.a(b, j) % P*d % P; out += [q*x % P for x in m]
    return out
def space(M, K):
    n = len(hb(kin(5), M, K)); nf = K+1+K//2+1; rows = []
    for l in range(1, 6):
        l2 = l % 5+1
        for _ in range(n//3+20):
            k = kin(5, par_a=(l, l2))
            if l in M and l2 in M: rows.append(hb(k, M, K, True)+[0]*nf); continue
            legs = [(l, l2)]+[((l2+i-1) % 5+1,) for i in range(1, 4)]; s = k.s(*legs[1], *legs[2]); u = k.s(*legs[2], *legs[3])
            h = [any(x in M for x in L) for L in legs]
            kind = 'alt' if h[1] == h[3] else 'adj_ab' if h[1] == h[2] else 'adj_bc'
            rows.append(hb(k, M, K)+[s*u % P*x % P for x in fv(K, kind, s, u)])
    N = np.array(flint_null(rows), dtype=object)
    B = np.array([hb(kin(5), M, K) for _ in range(n+10)], dtype=object); ev = N[:, :n].dot(B.T) % P
    return N[:, n:], rank(ev), rank(N[:, n:])
if __name__ == "__main__":
    random.seed(1)
    for K in (0, 1, 2):
        for M in ((4, 5), (3, 5)):
            F, h, r = space(M, K); names = [f"adj{K-q}{q}" for q in range(K+1)]+[f"alt{q}" for q in range(K//2+1)]
            print(f"order k={K}, M legs {M}: {h} functions H; relations on f:", ["0 = "+" + ".join(f"({rat(c)}) {n}" for c, n in zip(v, names) if c) for v in rref(np.array(null(F), dtype=object))[0]] if null(F) else "none")
