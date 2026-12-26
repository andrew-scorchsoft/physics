"""Twelve supercharges, five points, order Tr D^4F^4. MHV amplitude with M legs (i,j) is
delta^6(Q) <ij> H_ij / (<12><23><34><45><51>), and H_ij = 1 in the two-derivative theory.
H_ij <ij> must be a polynomial in brackets; on a pole <l,l+1>=0 it becomes -s u f of the four-point function."""
from six import *

def hbasis(k, M, K=2):
    """spanning set for H_ij: M=(4,5) neighbours or (3,5) not"""
    i, j = M; s5 = [k.s(1,2), k.s(2,3), k.s(3,4), k.s(4,5), k.s(1,5)]; e = k.eps(1,2,3,4)
    out = monos(s5, K+2)+[e*x % P for x in monos(s5, K)]
    d = inv(k.a(i, j)); oth = [l for l in range(1, 6) if l not in M]
    m1, m2 = monos(s5, K+1), [e*x % P for x in monos(s5, K-1)]
    for a, b in ((x, y) for x in oth for y in oth if x < y):
        q = k.a(i, a)*k.b(a, b) % P*k.a(b, j) % P*d % P
        out += [q*x % P for x in m1+m2]
    return out
def hmerge(k, M, l):
    """H on the pole <l,l+1>=0 as a vector over FN (None means the pole must be absent)"""
    l2 = l % 5+1
    if l in M and l2 in M: return None
    legs = [(l, l2)]+[((l2+i-1) % 5+1,) for i in range(1, 4)]        # cyclic order, merged leg first
    s = k.s(*legs[1], *legs[2]); u = k.s(*legs[2], *legs[3])          # s=s_{23}=s_{14}, u=s_{34}=s_{12} of merged amplitude
    h = [any(x in M for x in L) for L in legs]
    if h[1] == h[3]: kind = 'alt'
    else: kind = 'adj_ab' if h[1] == h[2] else 'adj_bc'
    return [-s*u % P*x % P for x in fvec(kind, s, u)]
def five_rows(M, npt):
    rows = []
    for l in range(1, 6):
        for _ in range(npt):
            k = kin(5, par_a=(l, l % 5+1)); m = hmerge(k, M, l)
            if m is None:                                             # <ij>=0: numerator <ij>H must vanish
                i, j = M; assert set(M) == {l, l % 5+1}; k2 = k
                s5 = [k.s(1,2), k.s(2,3), k.s(3,4), k.s(4,5), k.s(1,5)]; e = k.eps(1,2,3,4)
                n0 = len(monos(s5, 4))+len(monos(s5, 2)); r = [0]*n0
                oth = [x for x in range(1, 6) if x not in M]
                for a, b in ((x, y) for x in oth for y in oth if x < y):
                    q = k.a(i, a)*k.b(a, b) % P*k.a(b, j) % P
                    r += [q*x % P for x in monos(s5, 3)+[e*x % P for x in monos(s5, 1)]]
                rows.append(r+[0]*5)
            else: rows.append(hbasis(k, M)+[-x % P for x in m])
    return rows
def flint_null(rows):
    A = nmod_mat(len(rows), len(rows[0]), [int(x) % P for r in rows for x in r], P); X, nul = A.nullspace()
    return [[int(X[i, j]) for i in range(len(rows[0]))] for j in range(nul)]
def five_space(M):
    """independent H functions (as coefficient vectors, last five entries = f data)"""
    n = len(hbasis(kin(5), M)); N = flint_null(five_rows(M, n//3+20))
    # remove spanning-set redundancies by evaluating
    pts = [kin(5) for _ in range(120)]; B = np.array([hbasis(k, M) for k in pts], dtype=object)
    ev = (np.array(N, dtype=object)[:, :n].dot(B.T)) % P
    full = np.concatenate([ev, np.array(N, dtype=object)[:, n:]], axis=1)
    R, piv = rref(full.T); return [N[i] for i in piv], rank(np.array(N, dtype=object)[:, n:])
if __name__ == "__main__":
    random.seed(9)
    for M in ((4, 5), (3, 5)):
        t = time.time(); V, r = five_space(M)
        F = np.array(V, dtype=object)[:, -5:]
        print(f"M legs {M}: {len(V)} independent five-point functions, four-point data of rank {r}; contact terms {len(V)-rank(F)}; constraints on f:",
              [[str(rat(x)) for x in v] for v in null(F)], f"[{time.time()-t:.0f}s]")
