"""Twelve supercharges, six points, order Tr D^4F^4, with every pole tied to lower-point amplitudes.
Extends six.py: the residue on each two-particle pole must equal (five-point) x (three-point).
Usage: full.py [M legs]"""
from five import *

def nxt(l): return l % 6+1
def res_susy(k, pr, X, pair, alpha=None):
    """residue of 1/s_{l,l+1} on [l l+1]=0 for component `pr` in the two-derivative theory, times H_5"""
    l, m = pair; p = next(c for c in (0, 1) if k.lt[l-1][c] or k.lt[m-1][c])
    a, b = k.lt[l-1], k.lt[m-1]                                      # |l]=a0 t, |m]=b0 t with t=|m]
    r = a[p]*inv(b[p]) % P                                           # |l] = r |m]
    lamP = tuple((r*k.la[l-1][c]+k.la[m-1][c]) % P for c in (0, 1)); ltP = b
    br = lambda x, y: (x[0]*y[1]-x[1]*y[0]) % P
    nu = [0]*6; nu[l-1], nu[m-1] = br(lamP, k.la[l-1]), br(lamP, k.la[m-1])
    # legs of the five-point amplitude in cyclic order, the exchanged leg last
    oth = [(m+i-1) % 6+1 for i in range(1, 5)]
    k5 = Kin([k.la[i-1] for i in oth]+[lamP], [k.lt[i-1] for i in oth]+[ltP])
    den = br(k.la[l-1], k.la[m-1])*br(k.la[m-1], lamP) % P*br(lamP, k.la[l-1]) % P
    for i in range(1, 6): den = den*k5.a(i, i % 5+1) % P
    T4 = pr
    x = order_sign(T4)
    for t in T4: x = x*gam(k, t, nu) % P
    return x*inv(den) % P, k5, oth
def Mset5(S, oth):
    """M legs of the five-point amplitude as positions 1..5 (position 5 is the exchanged leg)"""
    ms = [i+1 for i, l in enumerate(oth) if l in S]
    if len(ms) == 1: ms.append(5)
    return tuple(ms) if len(ms) == 2 else None
def h_rot(k5, M):
    """rotate so that M becomes (4,5) or (3,5); returns pattern and rotated kinematics"""
    for r in range(5):
        N = tuple(sorted((x-1-r) % 5+1 for x in M))
        if N in ((4, 5), (3, 5)): return N, k5.cyc(r)
def compl(T4): return tuple(tuple(x for x in L6 if x not in t) for t in T4)

V5 = {}
def spaces():
    for M in ((4, 5), (3, 5)):
        V, _ = five_space(M); n = len(hbasis(kin(5), M))
        keep = slice(n, n+3) if M == (4, 5) else slice(n, n+5)       # (4,5) sees only f_adj, (3,5) sees both
        other = [i for i in range(n, n+5) if i not in range(n, n+5)[slice(keep.start-n, keep.stop-n)]]
        W = []                                                       # one representative per H function
        pts = np.array([hbasis(kin(5), M) for _ in range(60)], dtype=object); have = []
        for v in V:
            v = [0 if i in other else x for i, x in enumerate(v)]
            e = [int(x) for x in np.array(v[:n], dtype=object).dot(pts.T) % P]
            if rank(np.array(have+[e], dtype=object)) > len(have): have.append(e); W.append(v)
        V5[M] = (np.array([v[:n] for v in W], dtype=object), [v[n:] for v in W])
def T4of(S, pr): return pairing_T(S, pr)+(S,)

class Full(Six):
    def __init__(S_, S, parity=True, **kw):
        if not V5: spaces()
        S_.parity = parity
        super().__init__(S, **kw)
        S_.na = len(V5[(4, 5)][1]); S_.nb = len(V5[(3, 5)][1])
        S_.nh = (S_.na+S_.nb)*(1 if parity else 2)
        S_.fix_sign()
    def hvec(S_, k5, M, branch):
        """H_5 as a linear function of the five-point unknowns"""
        N, kr = h_rot(k5, M); ev = V5[N][0]; b = np.array(hbasis(kr, N), dtype=object); v = [int(x) for x in ev.dot(b) % P]
        out = [0]*S_.nh; o = (0 if N == (4, 5) else S_.na)+(0 if S_.parity or branch == 0 else S_.na+S_.nb)
        out[o:o+len(v)] = v; return out
    def fix_sign(S_):
        """overall sign of the two branches, from the sixteen-supercharge two-derivative Z1 at s34=0"""
        S_.bs = []
        for br in (0, 1):
            vals = set()
            for r in range(6):                                       # all rotations of Z1 share the same sign
                T4 = shiftT(Z1T, r); pair = ((3+r-1) % 6+1, (4+r-1) % 6+1)
                k = kin(6, par_b=pair) if br == 0 else kin(6, par_a=pair)
                kk, TT = (k, T4) if br == 0 else (k.swap(), compl(T4))
                x, _, _ = res_susy(kk, TT, S_, pair); c = k.cyc(r); s = c.s
                want = (1-s(2,4)*inv(s(2,3,4))-s(3,5)*inv(s(3,4,5))) % P
                q = want*inv(x) % P; assert q in (1, P-1), "two-derivative residue mismatch"; vals.add(q)
            assert len(vals) == 1; S_.bs.append(vals.pop())
    def known_res(S_, k, pr, pair):
        """residue at s_pair=0 of the known three-particle terms (8 columns)"""
        out = [0]*8; pair = set(pair)
        for A in CH:
            if (A, pr) not in S_.sg: continue
            B = tuple(l for l in ((A[2]+i-1) % 6+1 for i in range(1, 4))); c0 = S_.sg[A, pr]*S_.chan[A]*inv(k.s(*A)) % P
            for X, Y in ((A, B), (B, A)):                            # two-derivative side X, f side Y
                ins = [set(p) for p in pr if set(p) <= set(X)][0]
                if ins != pair: continue
                a, b, c = X; rx = k.s(a, c)                          # s_ik s_il/(s_ab s_bc) -> s_ac / s_pair
                x, y, _ = sab(k, Y); f = fvec(fourpt(S_.S, Y), x, y); w = side_factor(k, Y, pr)
                for i, z in enumerate(f): out[i] = (out[i]-c0*rx % P*w % P*z) % P
        return out
    def poly_res(S_, k, pr, pair):
        """residue at s_pair=0 of the unknown numerators, same ordering as poly()"""
        v = {I: k.s(*I) for I in PLANAR}; g = gluons(pr); out = []; E = [k.eps(*e) for e in EPS5] if S_.levi(pr) else []
        for m in range(len(g)+1):
            for sub in combinations(g, m):
                if any(set(a) & set(b) for a, b in combinations(sub, 2)): continue
                vv = [v[I] for I in PLANAR if I not in sub]; d = 1 if pair in sub else 0
                for x in sub:
                    if x != pair: d = d*inv(v[x]) % P
                out += [d*x % P for x in monos(vv, 3+m)] if d else [0]*len(monos(vv, 3+m))
                if E:
                    mm = monos(vv, 1+m); out += [d*e % P*x % P for e in E for x in mm]
        return out
    def res_rows(S_, i, pr, pair, br):
        k = kin(6, par_b=pair) if br == 0 else kin(6, par_a=pair)
        row = [0]*(S_.n+8+S_.nh); row[S_.off[i]:S_.off[i+1]] = S_.poly_res(k, pr, pair); row[S_.n:S_.n+8] = S_.known_res(k, pr, pair)
        cyc = pair if nxt(pair[0]) == pair[1] else (pair[1], pair[0]); T4 = T4of(S_.S, pr)
        kk, TT = (k, T4) if br == 0 else (k.swap(), compl(T4))
        x, k5, oth = res_susy(kk, TT, S_, cyc)
        M = Mset5(TT[3], oth); x = x*S_.bs[br]*S_.csign(T4, br) % P
        row[S_.n+8:] = [-x*h % P for h in S_.hvec(k5, M, br)]
        return row
    def csign(S_, T4, br): return 1
    def full_rows(S_, extra=25):
        n = S_.n+8+S_.nh; rows = []
        while len(rows) < S_.n+extra: rows += [r+[0]*S_.nh for r in S_.equation()]
        for i, pr in enumerate(S_.prs):
            for pair in gluons(pr):
                for br in (0, 1):
                    for _ in range(S_.sizes[i]//3+30 if len(gluons(pr)) == 1 else S_.sizes[i]//3): rows.append(S_.res_rows(i, pr, pair, br))
        # f data are read off from the five-point unknowns
        A, B = V5[(4, 5)][1], V5[(3, 5)][1]
        for cp in range(1 if S_.parity else 2):
            o = S_.n+8+cp*(S_.na+S_.nb)
            for j in range(3): r = [0]*n; r[S_.n+j] = 1; r[o:o+S_.na] = [-a[j] % P for a in A]; rows.append(r)
            for j in range(5): r = [0]*n; r[S_.n+j] = 1; r[o+S_.na:o+S_.na+S_.nb] = [-b[j] % P for b in B]; rows.append(r)
        return rows
    def solve_full(S_, **kw):
        """relations among the eight f data and the five-point unknowns after all numerators are eliminated"""
        rows = S_.full_rows(**kw); n = S_.n+8+S_.nh
        # put five-point unknowns before the f data so that they are eliminated first
        order = list(range(S_.n))+list(range(S_.n+8, n))+list(range(S_.n, S_.n+8))
        R, r = nmod_mat(len(rows), n, [int(row[j]) % P for row in rows for j in order], P).rref()
        rel, rel5 = [], []
        for i in range(r):
            lead = next(j for j in range(n) if int(R[i, j]))
            if lead >= n-8: rel.append([int(R[i, j]) for j in range(n-8, n)])
            elif lead >= S_.n: rel5.append([int(R[i, j]) for j in range(S_.n, n)])
        S_.rel5 = rel5; S_.R, S_.r, S_.order = R, r, order
        return rel

Z1P = {frozenset((1,5)), frozenset((2,6)), frozenset((3,4))}
def isz1(pr): return set(map(frozenset, pr)) == Z1P
if __name__ == "__main__":
    random.seed(11)
    for arg in sys.argv[1:] or ["123", "356"]:
        S = tuple(int(c) for c in arg)
        for name, lev in (("Levi-Civita allowed", lambda p: True), ("none in Z1", lambda p: not isz1(p))):
            t0 = time.time(); X = Full(S, levi=lev); rel = X.solve_full()
            print(f"M legs {S}: {name}: {X.n} numerators, branch signs {X.bs}; relations on f:", show(rel),
                  f"; relations left on {X.nh} five-point unknowns: {len(X.rel5)} [{time.time()-t0:.0f}s]", flush=True)
