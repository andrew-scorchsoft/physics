"""Exact arithmetic modulo a prime: spinor kinematics and linear algebra."""
import random
import numpy as np
from fractions import Fraction
P = 2**31 - 1

def inv(a): return pow(int(a) % P, P - 2, P)

class Kin:
    """n massless momenta, sum <a i>[i b] = 0. s_ij = <ij>[ij]."""
    def __init__(k, la, lt): k.la, k.lt, k.n = la, lt, len(la)
    def a(k, i, j): return (k.la[i-1][0]*k.la[j-1][1] - k.la[i-1][1]*k.la[j-1][0]) % P
    def b(k, i, j): return (k.lt[i-1][0]*k.lt[j-1][1] - k.lt[i-1][1]*k.lt[j-1][0]) % P
    def s(k, *I):
        return sum(k.a(i, j)*k.b(i, j) for x, i in enumerate(I) for j in I[x+1:]) % P
    def eps(k, i, j, l, m):
        return (k.b(i,j)*k.a(j,l) % P * k.b(l,m) % P * k.a(m,i)
              - k.a(i,j)*k.b(j,l) % P * k.a(l,m) % P * k.b(m,i)) % P
    def swap(k): return Kin(k.lt, k.la)                    # exchange < > and [ ]
    def cyc(k, r):                                         # leg i -> leg i+r
        r %= k.n
        return Kin(k.la[r:]+k.la[:r], k.lt[r:]+k.lt[:r])

def rnd(): return random.randrange(1, P)

def kin(n, par_a=None, par_b=None):
    """Random point; par_a=(i,j) makes <ij>=0, par_b=(i,j) makes [ij]=0."""
    la = [(rnd(), rnd()) for _ in range(n)]; lt = [(rnd(), rnd()) for _ in range(n)]
    if par_a:
        c = rnd(); i, j = par_a; la[j-1] = tuple(c*x % P for x in la[i-1])
    if par_b:
        c = rnd(); i, j = par_b; lt[j-1] = tuple(c*x % P for x in lt[i-1])
    free = [i for i in range(n) if i+1 not in (tuple(par_a or ()) + tuple(par_b or ()))][:2]
    x, y = free
    k = Kin(la, lt); d = inv(k.a(x+1, y+1))
    rest = [i for i in range(n) if i not in free]
    lt[x] = tuple(-d*sum(k.a(i+1, y+1)*lt[i][c] for i in rest) % P for c in (0, 1))
    lt[y] = tuple(-d*sum(k.a(x+1, i+1)*lt[i][c] for i in rest) % P for c in (0, 1))
    return Kin(la, lt)

def rref(M):
    M = np.array(M, dtype=object) % P if not isinstance(M, np.ndarray) else M % P
    M = M.astype(np.int64); piv = []; r = 0
    for c in range(M.shape[1]):
        if r == M.shape[0]: break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        q = r + nz[0]
        if q != r: M[[r, q]] = M[[q, r]]
        M[r] = M[r]*inv(M[r, c]) % P
        o = np.nonzero(M[:, c])[0]; o = o[o != r]
        M[o] = (M[o] - (M[o, c][:, None]*M[r][None, :]) % P) % P
        piv.append(c); r += 1
    return M[:r], piv

def rank(M): return len(rref(M)[1])

def null(M):
    R, piv = rref(M); n = R.shape[1]; out = []
    for f in [c for c in range(n) if c not in piv]:
        v = [0]*n; v[f] = 1
        for r, c in enumerate(piv): v[c] = int(-R[r, f]) % P
        out.append(v)
    return out

def rat(x):
    """Rational reconstruction."""
    x = int(x) % P; r0, r1, t0, t1 = P, x, 0, 1
    while r1*r1*2 > P: q = r0//r1; r0, r1, t0, t1 = r1, r0-q*r1, t1, t0-q*t1
    return Fraction(r1, t1)
