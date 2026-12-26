"""Leaner version of higher2.py: parity of Z1 is built in, so there are fewer unknowns and K = 6 is within reach.
Unknown: sixteen-supercharge amplitude whose Z1 is (even part) - (odd part of twelve-supercharge six-scalar terms).
Everything is evaluated for many points at once. Usage: higher3.py K label [seed [file.npz to save a solution]]   (label 0 = no extra terms)"""
import big; big.use_small_prime()
import sys, time
from n3 import singlets, drop, om, order_sign
from n4 import *

def vinv(a):
    r = np.ones_like(a); e = P-2; b = a % P
    while e:
        if e & 1: r = r*b % P
        b = b*b % P; e >>= 1
    return r
def vpow(a, n):
    r = np.ones_like(a)
    for _ in range(n): r = r*a % P
    return r
def stackK(ks): return Kin([(np.array([k.la[i][0] for k in ks]), np.array([k.la[i][1] for k in ks])) for i in range(6)],
                           [(np.array([k.lt[i][0] for k in ks]), np.array([k.lt[i][1] for k in ks])) for i in range(6)])
def vmonos(vals, d, m):
    lay = [(np.ones(m, dtype=np.int64), 0)]
    for _ in range(d): lay = [(x*vals[i] % P, i) for x, i0 in lay for i in range(i0, len(vals))]
    return [x for x, _ in lay]
def fev(K, s, u):
    return [(vpow(s, K-q)*vpow(u, q)+(vpow(s, q)*vpow(u, K-q) if 2*q != K else 0)) % P for q in fbasis(K)]
def geven(K, k, m):
    five = [k.s(1,2), k.s(1,6), k.s(5,6), k.s(2,3,4), k.s(3,4,5)]; lin = [k.s(1,2,3), k.s(2,3), k.s(4,5)]
    m0, m1 = vmonos(five, K+2, m), vmonos(five, K+1, m); return m0+[l*x % P for l in lin for x in m1]
def dodd(K, k, m, T, sing, Sm, sel=None):
    out = []
    for q in (k, k.swap()):
        v = [q.s(*I) for I in PLANAR]; sd = vmonos(v, K-2, m)
        if K >= 4: mm = vmonos(v, K-4, m); sd = sd+[q.eps(*e)*x % P for e in EPS5 for x in mm]
        cache = {}; sg = order_sign(tuple(T)+(tuple(Sm),)); res = []
        def M(A, t):
            if (A, t) not in cache: cache[A, t] = gam(q, t, om(q, A)) % P
            return cache[A, t]
        for si, terms in enumerate(sing):
            f = 0
            for X, c in terms: f = (f+c*(M(X[0], T[0])*M(X[1], T[1]) % P)*M(X[2], T[2])) % P
            f = f*sg % P; res += [f*x % P if sel is None or si*len(sd)+j in sel else None for j, x in enumerate(sd)]
        out.append(res)
    return [(a-b) % P for a, b in zip(*out) if a is not None]
OPP = 0.5                                     # share of extra points with legs 1 and 4 collinear
def wardx(k):
    """random linear relation among the six cyclic images of Z1; one at generic points, two when legs 1 and 4 are collinear"""
    nu = nubasis(k); v = null(np.array([quartic(k, shiftT(Z1T, r), nu) for r in range(6)], dtype=object).T)
    c = [rnd() for _ in v]; return [sum(a*x[i] for a, x in zip(c, v)) % P for i in range(6)]
def good(k):
    """replace a point where some denominator vanishes by accident (it matters with a 22-bit prime)"""
    b, a = k.b(1,4) == 0, k.a(1,4) == 0
    while any(k.s(*I) == 0 for I in PLANAR) or (k.b(1,4) == 0) != b or (k.a(1,4) == 0) != a: k = kin(6, par_b=(1,4) if b else None, par_a=(1,4) if a else None)
    return k
def zmat(K, k, m, dt):
    """rows: points; columns: G_even, C_even, seeds, a"""
    s = k.s; i34, i234, i345 = vinv(s(3,4)), vinv(s(2,3,4)), vinv(s(3,4,5)); na = len(fbasis(K)); a = [np.zeros(m, dtype=np.int64)]*na
    for c, x in ((s(1,6)*s(2,4) % P*s(5,6) % P*i34 % P*i234 % P, (s(1,6), s(5,6))), (s(1,2)*s(1,6) % P*s(3,5) % P*i34 % P*i345 % P, (s(1,2), s(1,6))),
                 (s(2,3)*s(2,4) % P*i234 % P, (s(2,3), s(3,4))), (s(3,5)*s(4,5) % P*i345 % P, (s(3,4), s(4,5)))):
        a = [(y+c*z) % P for y, z in zip(a, fev(K, *x))]
    G = [x*i34 % P for x in geven(K, k, m)]; C = vmonos([s(*I) for I in PLANAR], K+1, m)
    return np.stack(G+C+(dodd(K, k, m, *dt) if dt else [])+a, axis=1)
def backsub(M, piv, x):
    """fill in the pivot unknowns of x (others given) from the echelon form M x = 0"""
    n = M.shape[1]
    for i in range(len(piv)-1, -1, -1):
        p = piv[i]; t = 0
        for c in range(p+1, n, 400): t = (t+int(M[i, c:c+400] @ x[c:c+400])) % P
        x[p] = -t % P
    return x
def run(K, lab, log=print, save=None):
    t0 = time.time(); na = len(fbasis(K)); S = Sys(K, True); n5 = S.nV+S.nQ; one = stackK([kin(6)]); nGe = len(geven(K, one, 1)); evn = len(monos(list(range(9)), K+1)); dt = None; ns = 0
    if lab:
        T, Sm = drop(lab); sing = singlets(Sm); ks = [kin(6) for _ in range({2: 20, 3: 60, 4: 280, 5: 1000}.get(K, 3300))]
        D = np.stack(dodd(K, stackK(ks), len(ks), T, sing, Sm), axis=1).astype(np.float64); full = D.shape[1]; sel = set(big.echelon(D)); del D
        assert len(sel) < len(ks), "more points needed"; ns = len(sel); dt = (T, sing, Sm, sel)
    # independent even polynomials of degree K+1
    if K >= 4:
        me = evn-1; ks = [kin(6) for _ in range(evn+5)]; kk = stackK(ks); E = np.stack(vmonos([kk.s(*I) for I in PLANAR], K+1, len(ks)), axis=1).astype(np.float64); ce = big.echelon(E); del E
    else: ce = list(range(evn))
    keep = np.array(list(range(nGe))+[nGe+i for i in ce]+list(range(nGe+evn, nGe+evn+ns+na))); n = n5+len(keep)
    log(f"  K={K} label {lab}: {ns} independent twelve-supercharge odd parts, {n} unknowns [{time.time()-t0:.0f}s]", flush=True)
    S.nC = -15; E = S.eqs(); po = E.shape[0]; nG = S.nG; ao = S.off[3]
    five = np.arange(n5+5); half = np.arange(n5+5, n5+5+min(po-n5-5, 2*(nGe+15))); E = E[np.concatenate([five, half])]; po = len(E)
    ng = (len(keep)*9)//10+30; nx = int(len(keep)*OPP)+40; nw = ng+2*nx; M = np.zeros((po+nw, n)); M[:po, :n5+nGe] = E[:, :n5+nGe]; M[:po, n-na:] = E[:, ao:ao+na]
    # the pole equations hold for both branches; parity of Z1 means the Levi-Civita part of G is zero
    del E
    for st in range(0, nw, 128):
        ks = [kin(6) if st+i < ng else kin(6, par_b=(1,4)) if (st+i) % 2 else kin(6, par_a=(1,4)) for i in range(min(128, nw-st))]
        ks = [good(k) for k in ks]; W = np.array([wardx(k) for k in ks]); k = stackK(ks); t = 0
        for r in range(6): t = (t+W[:, r:r+1]*zmat(K, k.cyc(r), len(ks), dt)) % P
        M[po+st:po+st+len(ks), n5:] = t[:, keep]
    log(f"  matrix {M.shape} [{time.time()-t0:.0f}s]", flush=True)
    piv = big.echelon(M); r0 = sum(p < n-na for p in piv); R = M[r0:len(piv), n-na:].astype(np.int64)
    names = [f"a{K}{q}" for q in fbasis(K)]; R = rref(R.astype(object))[0] if len(R) else []
    log(f"K={K}", f"twelve, label {lab} dropped" if lab else "sixteen supercharges", f": free four-gluon numbers {na-len(R)} of {na}; relations:",
        ["0 = "+" + ".join(f"({rat(c)}) {x}" for c, x in zip(r, names) if c) for r in R] or "none", f"[{time.time()-t0:.0f}s]", flush=True)
    if save:                                       # an explicit solution with chosen four-gluon numbers
        free = [i for i in range(na) if i not in [next(j for j in range(na) if r[j]) for r in R]]; x = np.zeros(n)
        for j, i in enumerate(free): x[n-na+i] = [3, 5, 11, 2][j]
        x = backsub(M, piv, x); full = np.zeros(n5+nGe+evn, dtype=np.int32); idx = np.concatenate([np.arange(n5), n5+keep[:len(keep)-ns-na]]); full[idx] = x[:n-ns-na].astype(np.int32)
        np.savez_compressed(save, K=K, lab=lab, main=full, sel=np.array(sorted(sel), dtype=np.int32) if lab else np.zeros(0, dtype=np.int32), seeds=x[n-ns-na:n-na].astype(np.int32), a=x[n-na:].astype(np.int32))
if __name__ == "__main__":
    random.seed(int(sys.argv[3]) if len(sys.argv) > 3 else 8); run(int(sys.argv[1]), int(sys.argv[2]), save=sys.argv[4] if len(sys.argv) > 4 else None)
