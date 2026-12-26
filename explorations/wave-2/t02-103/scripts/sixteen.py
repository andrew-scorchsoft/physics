"""Twelve supercharges, six points: all sixteen six-scalar components of one superamplitude, at order
Tr D^(2K) F^4 with K=0,1,2, every pole fixed by four- and five-point amplitudes. Exact arithmetic mod 2^31-1.
Step 1 fits, for each component, the two-particle pole numerators as linear functions of the data
(f_adj, f_alt, products of F^4 numbers, five-point numbers). Step 2 imposes supersymmetry with free contact terms."""
import sys, time
from itertools import combinations, permutations, product
from flint import nmod_mat
from full import res_susy, Mset5, compl, nxt
from low import *
from n3 import singlets, dterm

L6 = range(1, 7); CH = ((1,2,3), (2,3,4), (3,4,5))
def other(A): return tuple((A[2]+i-1) % 6+1 for i in range(1, 4))
def rrefi(rows):
    A = nmod_mat(len(rows), len(rows[0]), [int(x) % P for r in rows for x in r], P); R, r = A.rref()
    piv = []
    for i in range(r): piv.append(next(j for j in range(piv[-1]+1 if piv else 0, len(rows[0])) if int(R[i, j])))
    return R, piv

class Five:
    """five-point functions H for M legs (4,5) and (3,5) at order K; coordinates = independent H's"""
    def __init__(F, K):
        F.K = K; F.nf = K+1+K//2+1; F.B = {}
        for M in ((4, 5), (3, 5)):
            n = len(hb(kin(5), M, K)); N = F.null(M, n); pts = np.array([hb(kin(5), M, K) for _ in range(40)], dtype=object); W = []; have = []
            for v in N:
                e = [int(x) for x in np.array(v[:n], dtype=object).dot(pts.T) % P]
                if rank(np.array(have+[e], dtype=object)) > len(have): have.append(e); W.append(v)
            F.B[M] = (np.array([v[:n] for v in W], dtype=object), [v[n:] for v in W])
        F.na, F.nb = len(F.B[4, 5][1]), len(F.B[3, 5][1]); F.n = F.na+F.nb
    def null(F, M, n):
        rows = []
        for l in range(1, 6):
            l2 = l % 5+1
            for _ in range(n//3+20):
                k = kin(5, par_a=(l, l2))
                if l in M and l2 in M: rows.append(hb(k, M, F.K, True)+[0]*F.nf); continue
                legs = [(l, l2)]+[((l2+i-1) % 5+1,) for i in range(1, 4)]; s = k.s(*legs[1], *legs[2]); u = k.s(*legs[2], *legs[3])
                h = [any(x in M for x in L) for L in legs]
                kind = 'alt' if h[1] == h[3] else 'adj_ab' if h[1] == h[2] else 'adj_bc'
                rows.append(hb(k, M, F.K)+[s*u % P*x % P for x in fv(F.K, kind, s, u)])
        return flint_null(rows)
    def vec(F, k5, M):
        for r in range(5):
            N = tuple(sorted((x-1-r) % 5+1 for x in M))
            if N in F.B: break
        v = [int(x) for x in F.B[N][0].dot(np.array(hb(k5.cyc(r), N, F.K), dtype=object)) % P]
        return v+[0]*F.nb if N == (4, 5) else [0]*F.na+v

def scalar_comps(S):
    """flavour triples (T1,T2,T3): each P leg carries two of the labels 1,2,3 and each M leg one; up to relabelling"""
    Pl = [l for l in L6 if l not in S]; seen = {}
    for a in product(range(3), repeat=3):
        for b in product(range(3), repeat=3):
            T = [[], [], []]
            for l, x in zip(Pl, a):
                for y in range(3):
                    if y != x: T[y].append(l)
            for l, y in zip(S, b): T[y].append(l)
            if all(len(t) == 3 for t in T): seen.setdefault(tuple(sorted(tuple(sorted(t)) for t in T)), 1)
    return sorted(seen)
def labels(T4, l): return {f for f in range(4) if l in T4[f]}
def six_directions(T4): return len({frozenset(labels(T4, l)) for l in L6}) == 6
Z1SET = lambda T4: sorted(map(sorted, T4)) == sorted(map(sorted, Z1T))

class Comp:
    def __init__(C, S, T, five, levi=True):
        C.S, C.T4, C.F, C.K, C.levi = S, tuple(T)+(tuple(S),), five, five.K, levi
        C.pairs = [p for p in PLANAR if len(p) == 2 and not labels(C.T4, p[0]) & labels(C.T4, p[1])]
        C.nd = five.nf+(3 if C.K == 2 else 0); C.N = C.nd+five.n
        C.terms()
    def ev(C, k, nu):
        x = order_sign(C.T4)
        for t in C.T4: x = x*gam(k, t, nu) % P
        return x
    def side(C, A):
        """exponents of (s_ab, s_bc, s_ac) in the four-scalar amplitude divided by F; None if no exchange"""
        ch = {frozenset(A[:2]): 0, frozenset(A[1:]): 1, frozenset((A[0], A[2])): 2}; e = [0, 0, 0]
        for t in C.T4:
            i = frozenset(set(t) & set(A))
            if len(i) == 2: e[ch[i]] += 1
            elif len(i) == 1: e[ch[frozenset(set(A)-i)]] += 1
            else: return None
        return tuple(x//2 for x in e) if all(x % 2 == 0 for x in e) else None
    def ratio(C, e, A):
        """side polynomial/(s_ab s_bc) on the three-particle pole: list of (coefficient fn, two-particle pole or None)"""
        a, b, c = A; ab, bc = tuple(sorted((a, b))), tuple(sorted((b, c)))
        x, y, z = (lambda k: k.s(a, b)), (lambda k: k.s(b, c)), (lambda k: k.s(a, c)); one = lambda k: 1
        return {(1,1,0): [(one, None)], (0,1,1): [(z, ab)], (1,0,1): [(z, bc)], (2,0,0): [(x, bc)], (0,2,0): [(y, ab)],
                (0,0,2): [(x, bc), (y, ab), (lambda k: 2, None)]}[e]
    def terms(C):
        """signs of the three-particle poles, all fixed by the two-derivative sixteen-supercharge theory"""
        C.ch = {}
        for A in CH:
            B = other(A); eA, eB = C.side(A), C.side(B)
            if eA is None or eB is None or fourkind(C.S, A) is None: continue
            k = kin3(A); x, y, z = k.s(*A[:2]), k.s(*A[1:]), k.s(A[0], A[2]); u, v, w = k.s(*B[:2]), k.s(*B[1:]), k.s(B[0], B[2])
            pol = lambda e, q: pow(q[0], e[0], P)*pow(q[1], e[1], P) % P*pow(q[2], e[2], P) % P
            f = pol(eA, (x, y, z))*pol(eB, (u, v, w)) % P*inv(x*y % P*u % P*v) % P
            r = sym_residue3(k, C.T4, A); q = r*inv(f) % P; assert q in (1, P-1), ("three-particle residue", C.T4, A)
            C.ch[A] = (1 if q == 1 else -1, eA, eB)
    def known(C, k, pair=None):
        """three-particle pole terms; with pair given, their residue at s_pair=0"""
        out = [0]*C.N
        for A, (sg, eA, eB) in C.ch.items():
            B = other(A); c0 = sg*inv(k.s(*A)) % P
            for X, eX, Y, eY in ((A, eA, B, eB), (B, eB, A, eA)):
                x, y, z = k.s(*Y[:2]), k.s(*Y[1:]), k.s(Y[0], Y[2]); w = pow(x, eY[0], P)*pow(y, eY[1], P) % P*pow(z, eY[2], P) % P
                r = 0
                for fn, p in C.ratio(eX, X):
                    if pair is None: r += fn(k)*(inv(k.s(*p)) if p else 1)
                    elif p == pair: r += fn(k)
                if r: 
                    for i, f in enumerate(fv(C.K, fourkind(C.S, Y), x, y)): out[i] = (out[i]-c0*r % P*w % P*f) % P
                if C.K == 2 and pair is None and X == A:
                    x2, y2, z2 = k.s(*X[:2]), k.s(*X[1:]), k.s(X[0], X[2]); w2 = pow(x2, eX[0], P)*pow(y2, eX[1], P) % P*pow(z2, eX[2], P) % P
                    j = C.F.nf+(fourkind(C.S, A) == 'alt')+(fourkind(C.S, B) == 'alt'); out[j] = (out[j]+c0*w*w2) % P
        return out
    def subs(C, lo): return [s for m in range(lo, 4) for s in combinations(C.pairs, m) if not any(set(a) & set(b) for a, b in combinations(s, 2))]
    def block(C, k, sub, pair=None):
        """numerator basis over the poles in sub (residue at s_pair=0 if pair is given)"""
        m = len(sub); d = 1
        for x in sub:
            if x != pair: d = d*inv(k.s(*x)) % P
        if pair is not None and pair not in sub: d = 0
        vv = [k.s(*I) for I in PLANAR if I not in sub]; out = [d*x % P for x in monos(vv, C.K+1+m)]
        if C.levi and C.K-1+m >= 0:
            mm = monos(vv, C.K-1+m); out += [d*k.eps(*e) % P*x % P for e in EPS5 for x in mm]
        return out
    def fit(C):
        """numerators over two-particle poles as linear functions of the C.N data; returns relations if none exist"""
        C.sub = C.subs(1); C.sol = None; C.rel = []
        if not C.pairs: return []
        k = kin(6); sz = [len(C.block(k, s)) for s in C.sub]; n = sum(sz); rows = []
        for p in C.pairs:
            cyc = p if nxt(p[0]) == p[1] else (p[1], p[0]); need = sum(z for z, s in zip(sz, C.sub) if p in s)
            for t in range(need+30):
                br = t % 2; k = kin(6, par_b=p) if br == 0 else kin(6, par_a=p); r = []
                for s in C.sub: r += C.block(k, s, p)
                kk, TT = (k, C.T4) if br == 0 else (k.swap(), compl(C.T4))
                x, k5, oth = res_susy(kk, TT, None, cyc); M = Mset5(TT[3], oth); kn = C.known(k, p)
                for i, h in enumerate(C.F.vec(k5, M)): kn[C.nd+i] = (kn[C.nd+i]-x*h) % P
                rows.append(r+kn)
        R, piv = rrefi(rows); C.sol = np.zeros((n, C.N), dtype=object)
        for i, p in enumerate(piv):
            if p < n: C.sol[p] = [-int(R[i, n+j]) % P for j in range(C.N)]
            else: C.rel.append([int(R[i, n+j]) for j in range(C.N)])
        return C.rel
    def value(C, k):
        """component minus contact terms, as a vector over the data"""
        v = np.array(C.known(k), dtype=object)
        if C.pairs:
            b = []
            for s in C.sub: b += C.block(k, s)
            v = (v+np.array(b, dtype=object).dot(C.sol)) % P
        return v
def fourkind(S, side):
    h = [l in S for l in side]
    if sum(h) not in (1, 2): return None
    return 'alt' if h[0] == h[2] else 'adj_ab' if h[0] == h[1] else 'adj_bc'
def kin3(A):
    from six import kin3pole
    return kin3pole(A)
def sym_residue3(k, T4, A):
    from six import sym_residue
    return sym_residue(k, T4, A)
def cubicT(k, T, S, nu):
    pol = [order_sign(tuple(T)+(tuple(S),))]
    for t in T:
        a, b = gam(k, t, nu[0]), gam(k, t, nu[1]); new = [0]*(len(pol)+1)
        for i, c in enumerate(pol): new[i] = (new[i]+c*a) % P; new[i+1] = (new[i+1]+c*b) % P
        pol = new
    return pol

def collinear(S, Ts, five, l, m, signs):
    """Point where two like legs are collinear and the scalar components no longer fix the superamplitude.
    Returns (kinematics, null vectors w, data rows): sum_i w_i A_i must equal w.data, the exchange residue
    (zero when l and m are not neighbours)."""
    MM = l in S; k = kin(6, par_b=(l, m)) if MM else kin(6, par_a=(l, m)); q = k if MM else k.swap()
    T4s = [tuple(T)+(tuple(S),) for T in Ts]; U = T4s if MM else [compl(T) for T in T4s]; SS = U[0][3]
    nu = nubasis(q); M = np.array([cubicT(q, u[:3], SS, nu) for u in U], dtype=object); W = np.array(null(M.T), dtype=object)
    D = np.zeros((len(Ts), five.n), dtype=object)
    if (m-l) % 6 in (1, 5):
        c = (l, m) if nxt(l) == m else (m, l); a, b = c; z = next(x for x in L6 if x not in c)
        ref = next(x for x in (tuple(sorted((a, y, w))) for y in L6 for w in L6 if len({a, y, w}) == 3))
        # overall factor K: residue = K * sign * prod_f gam(T_f, nu_res), taken from res_susy with a component that is non-zero there
        probe = tuple(tuple(sorted((a, x, y))) for x, y in combinations([x for x in L6 if x not in c], 2))[:4]
        x, k5, oth = res_susy(q, probe, None, c); Mf = Mset5(SS, oth)
        nz = [0]*6; nz[a-1], nz[b-1] = q.b(b, z), q.b(z, a)
        p = order_sign(probe)
        for t in probe: p = p*gam(q, t, nz) % P
        K = x*inv(p) % P                                             # includes the rescaling rho^4
        h = np.array(five.vec(k5, Mf), dtype=object)
        for i, u in enumerate(U):
            lin = [t for t in u[:3] if a not in t and b not in t]; assert lin
            if len(lin) > 1: continue
            r = order_sign(u)*inv(q.a(a, b)) % P*K % P
            for t in u:
                if t == lin[0]:                                      # gam = [ab] nu_z <..>, with [ab] cancelled
                    e = [0]*6; e[z-1] = 1; r = r*gam(q, t, e) % P
                else: r = r*gam(q, t, nz) % P
            D[i] = h*r % P
    return k, W, D

def analyse(S, five, levi, comps=None, pairs=None):
    """returns (relations on the data, number of independent contact solutions, number of components)"""
    Ts = comps or scalar_comps(S); Cs = [Comp(S, T, five, levi(tuple(T)+(tuple(S),))) for T in Ts]; rel = []
    for C in Cs: rel += C.fit()
    N = Cs[0].N; nd = Cs[0].nd; sz = [len(C.block(kin(6), ())) for C in Cs]; off = np.cumsum([0]+sz); n = int(off[-1]); rows = []
    big = max(sz); full = next(C for C in Cs if len(C.block(kin(6), ())) == big)
    like = [(a, b) for a, b in combinations(L6, 2) if (a in S) == (b in S)] if pairs is None else pairs
    def add(k, W, D=None):
        bl = np.array(full.block(k, ()), dtype=np.int64); val = np.array([C.value(k) for C in Cs], dtype=object)
        if D is not None: val[:, nd:] = (val[:, nd:]-D) % P
        for w in np.array([[rnd() for _ in W] for _ in range(min(2, len(W)))], dtype=object).dot(W) % P:
            rows.append(np.concatenate([bl[:z]*int(c) % P for z, c in zip(sz, w)]+[(w.dot(val) % P).astype(np.int64)]))
    for _ in range((n+N)//2+20):
        k = kin(6); nu = nubasis(k); add(k, np.array(null(np.array([cubicT(k, T, S, nu) for T in Ts], dtype=object).T), dtype=object))
    for l, m in like:
        for _ in range(n//EXTRA+15): add(*collinear(S, Ts, five, l, m, None))
    R, piv = rrefi(rows); rel += [[int(R[i, n+j]) for j in range(N)] for i, p in enumerate(piv) if p >= n]
    A = nmod_mat(sum(p < n for p in piv), n, [int(R[i, j]) for i, p in enumerate(piv) if p < n for j in range(n)], P); X, nul = A.nullspace()
    pts = [kin(6) for _ in range(12)]
    X = np.array([[int(X[i, j]) for i in range(n)] for j in range(nul)], dtype=object).reshape(nul, n); vals = []
    for q in pts:
        for i, C in enumerate(Cs): vals.append(X[:, off[i]:off[i+1]].dot(np.array(C.block(q, ()), dtype=object)) % P)
    return rel, rank(np.array(vals, dtype=object)) if nul else 0, len(Cs)
EXTRA = 5

def data_names(five):
    K = five.K
    return [f"adj{K-q}{q}" for q in range(K+1)]+[f"alt{K-q}{q}" for q in range(K//2+1)]+(["adj00*adj00", "adj00*alt00", "alt00*alt00"] if K == 2 else [])
def links(five):
    """f data expressed through the five-point unknowns"""
    nd = five.nf+(3 if five.K == 2 else 0); out = []
    for M, o, js in (((4, 5), 0, range(five.K+1)), ((3, 5), five.na, range(five.nf))):
        for j in js:
            r = [0]*(nd+five.n); r[j] = 1
            for i, v in enumerate(five.B[M][1]): r[nd+o+i] = -v[j] % P
            out.append(r)
    return out
def on_f(rel, five, extra=()):
    """eliminate five-point unknowns; return relations among f data and the number of relations left on the rest"""
    nd = five.nf+(3 if five.K == 2 else 0); rows = [list(r[nd:])+list(r[:nd]) for r in list(rel)+links(five)+list(extra)]
    R, piv = rref(np.array(rows, dtype=object)); names = data_names(five)
    return ["0 = "+" + ".join(f"({rat(R[i, five.n+j])}) {names[j]}" for j in range(nd) if R[i, five.n+j]) for i, p in enumerate(piv) if p >= five.n] or "none", sum(p < five.n for p in piv)
if __name__ == "__main__":
    random.seed(12); K = int(sys.argv[1]); S = tuple(int(c) for c in sys.argv[2]); five = Five(K)
    for name, lev in (("Levi-Civita allowed", lambda T: True), ("none in Z1", lambda T: not Z1SET(T)), ("none in any six-scalar component", lambda T: False)):
        t0 = time.time(); rel, c, m = analyse(S, five, lev); f, left = on_f(rel, five)
        print(f"K={K} M legs {S}: {name}: {m} components, {c} six-point contact solutions; {five.n} five-point numbers, {left} relations on them; relations on f: {f} [{time.time()-t0:.0f}s]", flush=True)
