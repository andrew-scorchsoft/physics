"""Decisive run for order Tr D^4F^4 (K=2). Same equations as sixteen.py, but fast (many points at once) and it
saves the full list of linear relations on (four-gluon data, five-point numbers) for each leg pattern, so that
conditions on different superamplitudes can be combined by combine.py.
Usage: decide.py K Mlegs outfile.json [sixteen]. FLINT=1 in the environment uses the prime 2^31-1 instead of 4194301."""
import json, os, sys, time
import big
if not os.environ.get("FLINT"): big.use_small_prime()     # default: 22-bit prime with block elimination; FLINT=1: 2^31-1
import sixteen as X
from sixteen import *
from ff import inv as inv1

def invv(a):
    if isinstance(a, np.ndarray): return np.array([inv1(x) for x in a], dtype=np.int64)
    return inv1(a)
class Batch:
    """many kinematic points at once, with the same interface as Kin for s, eps"""
    def __init__(b, ks): b.ks, b.c, b.m = ks, {}, len(ks)
    def s(b, *I):
        if ('s', I) not in b.c: b.c['s', I] = np.array([k.s(*I) for k in b.ks], dtype=np.int64)
        return b.c['s', I]
    def eps(b, *I):
        if ('e', I) not in b.c: b.c['e', I] = np.array([k.eps(*I) for k in b.ks], dtype=np.int64)
        return b.c['e', I]
    def full(b, x): return x if isinstance(x, np.ndarray) and x.ndim else np.full(b.m, int(x) % P, dtype=np.int64)
X.inv = invv                                  # Comp.block uses the module-level inv
def monosv(vals, d):
    """same order as n4.monos, built recursively"""
    lay = [((), 1, 0)]
    for _ in range(d): lay = [(c+(i,), x*vals[i] % P if c else vals[i], i) for c, x, i0 in lay for i in range(i0, len(vals))]
    return [x for _, x, _ in lay]
X.monos = monosv
def blockv(C, B, sub, pair=None):
    return np.stack([B.full(x) for x in C.block(B, sub, pair)], axis=1)
def matmod(A, S):
    """A (int64, m x n) times S (object/int, n x N) mod P without overflow"""
    S = np.array(S, dtype=object).astype(np.int64); A = A.astype(np.int64); out = np.zeros((A.shape[0], S.shape[1]), dtype=np.int64)
    S0, S1 = S & 0xFFFF, S >> 16
    A0, A1 = A & 0xFFFF, A >> 16
    for c in range(0, A.shape[1], 16384):
        s = slice(c, c+16384)
        hh = A1[:, s] @ S1[s] % P; mid = (A1[:, s] @ S0[s] + A0[:, s] @ S1[s]) % P; ll = A0[:, s] @ S0[s] % P
        out = (out+((hh*65536 % P+mid) % P*65536 % P+ll)) % P
    return out
def flintm(M):
    M = np.asarray(M).astype(np.int64) % P; return nmod_mat(M.shape[0], M.shape[1], M.ravel().tolist(), P)
def rrefm(M):
    R, r = flintm(M).rref(); piv = []
    for i in range(r): piv.append(next(j for j in range(piv[-1]+1 if piv else 0, M.shape[1]) if int(R[i, j])))
    return R, piv
def fitv(C):
    C.sub = C.subs(1); C.sol = None; C.rel = []
    if not C.pairs: return
    sz = [len(C.block(kin(6), s)) for s in C.sub]; n = sum(sz); M = []
    for p in C.pairs:
        cyc = p if nxt(p[0]) == p[1] else (p[1], p[0]); need = sum(z for z, s in zip(sz, C.sub) if p in s)
        for br in (0, 1):
            ks = [kin(6, par_b=p) if br == 0 else kin(6, par_a=p) for _ in range(need//2+15)]; B = Batch(ks); kns = []
            for k in ks:
                kk, TT = (k, C.T4) if br == 0 else (k.swap(), compl(C.T4))
                x, k5, oth = res_susy(kk, TT, None, cyc); Mf = Mset5(TT[3], oth); kn = C.known(k, p)
                for i, h in enumerate(C.F.vec(k5, Mf)): kn[C.nd+i] = (kn[C.nd+i]-x*h) % P
                kns.append([int(x) % P for x in kn])
            M.append(np.concatenate([blockv(C, B, s, p) for s in C.sub]+[np.array(kns, dtype=np.int64)], axis=1))
    R, piv = rrefm(np.concatenate(M)); C.sol = np.zeros((n, C.N), dtype=object)
    for i, p in enumerate(piv):
        if p < n: C.sol[p] = [-int(R[i, n+j]) % P for j in range(C.N)]
        else: C.rel.append([int(R[i, n+j]) for j in range(C.N)])
def valuev(C, B):
    v = np.array([[int(x) % P for x in C.known(k)] for k in B.ks], dtype=np.int64)
    return (v+matmod(np.concatenate([blockv(C, B, s) for s in C.sub], axis=1), C.sol)) % P if C.pairs else v

def six_comps(S):
    """the six components with six different scalars. With SU(3) R-symmetry the other ten are fixed sums of these"""
    return [T for T in scalar_comps(S) if six_directions(tuple(T)+(tuple(S),))]
COL = 2                                       # collinear points per pair = (numerators per component)/COL + 15
class Decide:
    def __init__(D, K, S, five=None, log=print, comps=None):
        D.S, D.K, D.five = S, K, five or Five(K); D.Ts = comps or six_comps(S); D.t0 = time.time(); D.log = log; D.cache = {}; D.red = {}
        D.pts()
    def comp(D, i, levi):
        if (i, levi) not in D.cache:
            C = Comp(D.S, D.Ts[i], D.five, levi); fitv(C)
            D.cache[i, levi] = (C, valuev(C, D.B)); D.log(f"  component {i} levi={levi} pairs={C.pairs} rels={len(C.rel)} [{time.time()-D.t0:.0f}s]", flush=True)
        return D.cache[i, levi]
    def pts(D):
        """points and supersymmetry weights: generic ones, then collinear ones"""
        five, S = D.five, D.S; nd = five.nf+(3 if D.K == 2 else 0); D.nd = nd; D.N = nd+five.n
        C0 = Comp(S, D.Ts[0], five, True); D.nb = len(C0.block(kin(6), ())); C0 = Comp(S, D.Ts[0], five, False); D.nb0 = len(C0.block(kin(6), ()))
        D.C0 = Comp(S, D.Ts[0], five, True); n = D.nb*len(D.Ts); ks, W, Dd = [], [], []
        def add(k, w, d):
            for c in np.array([[rnd() for _ in w] for _ in range(min(2, len(w)))], dtype=object).dot(np.array(w, dtype=object)) % P:
                ks.append(k); W.append([int(x) for x in c]); Dd.append([0]*nd+[int(x) for x in c.dot(d) % P] if d is not None else [0]*D.N)
        for _ in range((n+D.N)//2+20):
            k = kin(6); nu = nubasis(k); add(k, null(np.array([cubicT(k, T, S, nu) for T in D.Ts], dtype=object).T), None)
        for l, m in [(a, b) for a, b in combinations(L6, 2) if (a in S) == (b in S)]:
            for _ in range(D.nb//COL+15):
                k, w, d = collinear(S, D.Ts, five, l, m, None); add(k, w, d)
        D.B = Batch(ks); D.W = np.array(W, dtype=np.int64); D.D = np.array(Dd, dtype=np.int64)
        D.cb = blockv(D.C0, D.B, ())
        D.log(f"  {len(ks)} points [{time.time()-D.t0:.0f}s]", flush=True)
    def redundant(D, l):
        """linear relations inside the spanning set of contact numerators (Gram identities)"""
        if l not in D.red:
            z = D.nb if l else D.nb0; B = Batch([kin(6) for _ in range(z+10)]); D.red[l] = z-flintm(blockv(D.C0, B, ())[:, :z]).rank()
        return D.red[l]
    def solve(D, levi):
        """levi: function of the component -> Levi-Civita part allowed. Returns (reduced relations, contact dimension)"""
        fl = [bool(levi(tuple(T)+(tuple(D.S),))) for T in D.Ts]; blocks = []; data = (P-D.D) % P; rel = []; sizes = []
        for i, l in enumerate(fl):
            C, v = D.comp(i, l); rel += C.rel; w = D.W[:, i:i+1]
            z = D.nb if l else D.nb0; sizes.append(z); blocks.append(D.cb[:, :z]*w % P); data = (data+v*w) % P
        n = sum(sizes); M = np.concatenate(blocks+[data], axis=1); blocks.clear()
        if big.PB == P:
            M = M.astype(np.float64); piv = big.echelon(M); r0 = sum(p < n for p in piv); rel += M[r0:len(piv), n:].astype(np.int64).tolist()
        else:
            R, piv = rrefm(M); r0 = sum(p < n for p in piv); rel += [[int(R[i, n+j]) for j in range(D.N)] for i in range(r0, len(piv))]
        D.rows = len(M); dim = n-r0-sum(D.redundant(l) for l in fl)
        red = [[int(x) for x in r] for r in rref(np.array(rel, dtype=object))[0]] if rel else []
        return red, dim
CASES = {"levi": lambda T: True, "z1": lambda T: not Z1SET(T), "all": lambda T: False}
if __name__ == "__main__":
    random.seed(21); K = int(sys.argv[1]); S = tuple(int(c) for c in sys.argv[2]); D = Decide(K, S, comps=scalar_comps(S) if 'sixteen' in sys.argv else None); out = {}
    for name, lev in CASES.items():
        if name == "z1" and all(lev(tuple(T)+(tuple(S),)) for T in D.Ts): continue
        rel, dim = D.solve(lev); out[name] = {"relations": rel, "contact": dim}
        f, left = on_f(rel, D.five)
        print(f"K={K} M legs {S} [{name}]: contact {dim} ({D.rows} equations); {left} relations on five-point numbers; on f: {f} [{time.time()-D.t0:.0f}s]", flush=True)
    if len(sys.argv) > 3 and sys.argv[3].endswith('json'): json.dump(out, open(sys.argv[3], "w"))
