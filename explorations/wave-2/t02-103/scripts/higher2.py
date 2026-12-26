"""Same question as higher.py, solved in one step with a 22-bit prime and block elimination, so K = 5 is within reach.
Usage: higher2.py K label [seed]   (label 0 = sixteen supercharges only)"""
import big; big.use_small_prime()
import sys, time
from n3 import om, singlets, dterm, drop
import n3
from n4 import *

def parts(k, d):
    v = [k.s(*I) for I in PLANAR]; e = [k.eps(*x) for x in EPS5]
    return monos(v, d), [a*b % P for a in e for b in monos(v, d-2)] if d >= 2 else []
def seeds(k, d): a, b = parts(k, d); return a+b
def indep(fn, n):
    """indices of an independent subset of the functions fn(k), k random"""
    M = np.array([fn(kin(6)) for _ in range(n)], dtype=np.float64); return big.echelon(M)
def run(K, lab, log=print):
    t0 = time.time(); S = Sys(K, True); na = S.na; n5, nG = S.nV+S.nQ, S.nG
    oddn = len(parts(kin(6), K+1)[1]); evn = len(parts(kin(6), K+1)[0])
    keep = indep(lambda k: parts(k, K+1)[1], {2: 60, 3: 200, 4: 620, 5: 1670, 6: 3920}.get(K, oddn+10)); assert len(keep) < {2: 60, 3: 200, 4: 620, 5: 1670, 6: 3920}[K]
    sd = []
    if lab:
        T, Sm = drop(lab); fo = lambda k: [(x-y) % P for x, y in zip(*[[a*b % P for a in dterm(q, Sm, [T])[0] for b in seeds(q, K-2)] for q in (k, k.swap())])]
        ns = 6*len(seeds(kin(6), K-2)); sd = indep(fo, min(ns, len(keep))+10)
    cols = list(range(n5+nG+evn))+[n5+nG+evn+i for i in keep]; m0 = len(cols); ns = len(sd); n = m0+ns+na
    log(f"  K={K} label {lab}: {len(keep)} odd contact functions, {ns} independent twelve-supercharge odd parts, {n} unknowns [{time.time()-t0:.0f}s]", flush=True)
    rows = []; ao = S.off[3]; cols = np.array(cols)
    def add(full, s=None): 
        full = np.asarray(full, dtype=np.int64); r = np.zeros(n); r[:m0] = full[cols] % P; r[m0+ns:] = full[ao:ao+na] % P
        if s is not None: r[m0:m0+ns] = s
        rows.append(r)
    nC, nCs = S.nC, len(keep)+evn; S.nC = -14                    # poles from n4.eqs, Ward rows added here
    for r in S.eqs(): add(r)
    S.nC = nC
    for _ in range(nCs+25):
        k = kin(6); c = ward(k); t = np.zeros(S.n, dtype=np.int64)
        for r in range(6): t = (t+S.zrow(k.cyc(r), c[r])) % P
        add(t)
    for _ in range(len(keep)+nG+25):
        k = kin(6); z = (S.zrow(k)-S.zrow(k.swap())) % P; f = None
        if lab: q = fo(k); f = [q[i] for i in sd]
        add(z, f)
    M = np.stack(rows); rows.clear(); log(f"  matrix {M.shape} [{time.time()-t0:.0f}s]", flush=True)
    piv = big.echelon(M); r0 = sum(p < m0+ns for p in piv); R = M[r0:len(piv), m0+ns:].astype(np.int64)
    names = [f"a{K}{q}" for q in fbasis(K)]; R = rref(R.astype(object))[0] if len(R) else []
    log(f"K={K}", f"twelve, label {lab} dropped" if lab else "sixteen supercharges", f": free four-gluon numbers {na-len(R)} of {na}; relations:",
        ["0 = "+" + ".join(f"({rat(c)}) {x}" for c, x in zip(r, names) if c) for r in R] or "none", f"[{time.time()-t0:.0f}s]", flush=True)
if __name__ == "__main__":
    random.seed(int(sys.argv[3]) if len(sys.argv) > 3 else 8); run(int(sys.argv[1]), int(sys.argv[2]))
