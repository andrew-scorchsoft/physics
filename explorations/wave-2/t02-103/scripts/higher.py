"""Do the relations persist at higher orders with twelve supercharges? A test that can prove failure only.
At order K: all sixteen-supercharge solutions linear in the order-K data (arXiv 2601.11705 construction, n4.py),
plus twelve-supercharge six-scalar terms Q^6 Qbar^6 [singlet x polynomial]. Which four-gluon data survive when Z1 has no
Levi-Civita term? Usage: higher.py Kmax"""
import sys, time
from n3 import *
from flint import nmod_mat

def seeds(k, d):
    """polynomials of degree d in the invariants, with and without one Levi-Civita factor"""
    v = [k.s(*I) for I in PLANAR]; out = monos(v, d)
    if d >= 2: out += [k.eps(*e)*x % P for e in EPS5 for x in monos(v, d-2)]
    return out
def hom(K):
    """homogeneous sixteen-supercharge solutions (all products of lower-order data set to zero)"""
    S = Sys(K, True); E = S.eqs()
    E = E[:, :S.off[4]]; A = nmod_mat(E.shape[0], E.shape[1], [int(x) for x in E.ravel()], P); X, nul = A.nullspace()
    return S, np.array([[int(X[i, j]) for i in range(E.shape[1])] for j in range(nul)], dtype=object)
def nullv(M):
    A = nmod_mat(len(M), len(M[0]), [int(x) % P for r in M for x in r], P); X, nul = A.nullspace()
    return np.array([[int(X[i, j]) for i in range(len(M[0]))] for j in range(nul)], dtype=object).reshape(nul, len(M[0]))
def run(K, labs=(None, 1, 2, 4), HV=None):
    S, V = HV or hom(K); m = S.na; F = V[:, S.off[3]:S.off[3]+m]; names = [f"a{K}{q}" for q in fbasis(K)]; res = {}
    zr = lambda k: [int(x) for x in S.zrow(k)[:S.off[4]]]
    for lab in labs:
        nd = 0 if lab is None else len(seeds(kin(6), K-2))*6; n = len(V)+nd; rows = []
        if lab: T, Sm = drop(lab)
        for _ in range(n+20):
            k = kin(6); z = V.dot(np.array(zr(k), dtype=object)-np.array(zr(k.swap()), dtype=object)) % P; r = list(z)
            if lab:
                f = lambda q: [a*b % P for a in dterm(q, Sm, [T])[0] for b in seeds(q, K-2)]
                r += [(x-y) % P for x, y in zip(f(k), f(k.swap()))]
            rows.append(r)
        N = nullv(rows); D = N[:, :len(V)].dot(F) % P if len(N) else np.zeros((1, m), dtype=object)
        rel = null(D) if D.any() else null(np.zeros((1, m), dtype=object))
        res[lab] = rank(D) if D.any() else 0
        R = rref(np.array(rel, dtype=object))[0] if rel else []
        print(f"K={K}", "sixteen supercharges" if lab is None else f"twelve, label {lab} dropped", f": free four-gluon numbers {res[lab]} of {m}; relations:",
              ["0 = "+" + ".join(f"({rat(c)}) {x}" for c, x in zip(r, names) if c) for r in R] or "none", f"[{nd} extra terms]", flush=True)
    return res
if __name__ == "__main__":
    random.seed(4)
    for K in range(2, int(sys.argv[1])+1): t = time.time(); run(K); print(f"  [{time.time()-t:.0f}s]", flush=True)
