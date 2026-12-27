"""Tree graviton amplitudes from scratch: Berends-Giele gluon currents + KLT.
Frame: lambda_i = (1, z_i), lambda~_i free. Legs n-1, n absorb momentum conservation.
Couplings and overall constants are dropped. Arithmetic is generic (Fraction or mpf)."""
from itertools import permutations
from functools import lru_cache

def ang(a, b): return a[0]*b[1] - a[1]*b[0]
sq = ang
def dot(P, Q): return (P[0]*Q[3] + P[3]*Q[0] - P[1]*Q[2] - P[2]*Q[1]) / 2
def outer(l, t): return (l[0]*t[0], l[0]*t[1], l[1]*t[0], l[1]*t[1])
def lin(*cv): return tuple(sum(c*v[k] for c, v in cv) for k in range(4))

def complete(z, lt):
    """z: n numbers; lt: first n-2 lambda~. Returns (lam, lt) conserving momentum."""
    n = len(z); lam = [(z[0]*0 + 1, x) for x in z]
    a, b = lam[n-2], lam[n-1]; d = ang(a, b)
    ta = tuple(-sum(ang(lam[i], b)*lt[i][k] for i in range(n-2))/d for k in (0, 1))
    tb = tuple(-sum(ang(lam[i], a)*lt[i][k] for i in range(n-2))/(-d) for k in (0, 1))
    return lam, list(lt) + [ta, tb]

def gluon(lam, lt, hel, refs=((3, 7), (5, -2))):
    """Returns A(order) for colour-ordered tree gluon amplitudes."""
    n = len(lam); mom = [outer(lam[i], lt[i]) for i in range(n)]
    ra, rt = refs; pol = []
    for i in range(n):
        if hel[i] > 0:
            d = ang(ra, lam[i]); pol.append(tuple(x/d for x in outer(ra, lt[i])))
        else:
            d = sq(lt[i], rt); pol.append(tuple(x/d for x in outer(lam[i], rt)))
    @lru_cache(None)
    def P(o): return lin(*[(1, mom[i]) for i in o])
    @lru_cache(None)
    def top(o):
        T = []; m = len(o)
        for k in range(1, m):
            a, b = o[:k], o[k:]; Ja, Jb = J(a), J(b); Pa, Pb = P(a), P(b)
            ab = dot(Ja, Jb)
            T.append((1, lin((2*dot(Pb, Ja), Jb), (-2*dot(Pa, Jb), Ja), (ab, Pa), (-ab, Pb))))
        for k in range(1, m-1):
            for l in range(k+1, m):
                x, y, w = J(o[:k]), J(o[k:l]), J(o[l:])
                T.append((1, lin((2*dot(x, w), y), (-dot(x, y), w), (-dot(y, w), x))))
        return lin(*T)
    @lru_cache(None)
    def J(o):
        if len(o) == 1: return pol[o[0]]
        p = P(o); s = dot(p, p); return tuple(x/s for x in top(o))
    return lambda o: dot(top(tuple(o[:-1])), pol[o[-1]])

def graviton(lam, lt, hel, refs=((3, 7), (5, -2)), fixed=None):
    """KLT with an (n-3)! x (n-3)! momentum kernel. fixed = the three special legs."""
    n = len(lam); A = gluon(lam, lt, hel, refs)
    f, y, w = fixed or (n-3, n-2, n-1)
    rest = [i for i in range(n) if i not in (f, y, w)]
    s = [[ang(lam[i], lam[j])*sq(lt[i], lt[j]) for j in range(n)] for i in range(n)]
    perms = list(permutations(rest))
    L = {a: A((f,)+a+(y, w)) for a in perms}; R = {b: A((f,)+b+(w, y)) for b in perms}
    tot = 0
    for a in perms:
        for b in perms:
            pos = {x: k for k, x in enumerate(b)}; S = 1
            for i, x in enumerate(a):
                S = S*(s[f][x] + sum(s[u][x] for u in a[:i] if pos[u] < pos[x]))
            tot = tot + L[a]*S*R[b]
    return tot
