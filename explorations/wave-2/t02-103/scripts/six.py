"""Twelve supercharges, one six-point superamplitude, order Tr D^4F^4.
Unknowns: f_adj (3 numbers), f_alt (2), products of the F^4 numbers, and every numerator polynomial of
several six-scalar components. Equations: the linear relations supersymmetry imposes between them.
Exact arithmetic modulo 2^31-1. Usage: six.py [M legs, default 356 123]"""
import sys, time
from itertools import combinations, combinations_with_replacement as cwr
from flint import nmod_mat
from n3 import *

CH = ((1,2,3), (2,3,4), (3,4,5))
def pairing_T(S, pr):
    """flavour triples when P leg p is conjugate to M leg pr[p]: pair number j misses/carries flavour j"""
    F = [[], [], []]
    for j, (p, m) in enumerate(pr):
        F[j].append(m)
        for x in range(3):
            if x != j: F[x].append(p)
    return tuple(tuple(sorted(f)) for f in F)
def pairings(S):
    Pl = [l for l in L6 if l not in S]
    return [tuple(zip(Pl, m)) for m in permutations(S)]
def adj(a, b): return (b-a) % 6 in (1, 5)
def gluons(pr): return [tuple(sorted(x)) for x in pr if adj(*x)]

def fourpt(S, side):
    """side = three consecutive legs (a,b,c); returns kind and which legs form the equal-helicity pair"""
    h = [l in S for l in side]
    if sum(h) not in (1, 2): return None
    if h[0] == h[2]: return 'alt'                      # P M P (M) or M P M (P)
    return 'adj_ab' if h[0] == h[1] else 'adj_bc'
def sab(k, side): a, b, c = side; return k.s(a, b), k.s(b, c), k.s(a, c)
FK = [('adj', 2, 0), ('adj', 1, 1), ('adj', 0, 2), ('alt', 0), ('alt', 1)]
FN = ["adj20", "adj11", "adj02", "alt0", "alt1"]       # f_adj=sum c_ij S^i U^j (S = like-helicity pair); f_alt = alt0 (s^2+u^2)+alt1 s u
FAC0 = {'alt': 1, 'adj_ab': 0, 'adj_bc': 0}
def fvec(kind, x, y):
    """k=2 four-point function on (s_ab,s_bc) as a vector over FN"""
    if kind == 'alt': return [0, 0, 0, (x*x+y*y) % P, x*y % P]
    if kind == 'adj_bc': x, y = y, x
    return [x*x % P, x*y % P, y*y % P, 0, 0]

def side_factor(k, side, pr):
    """product s_ik s_il for the conjugate pair inside `side`; None if there is no such pair"""
    x, y, z = sab(k, side); a, b, c = side
    ins = [set(p) for p in pr if set(p) <= set(side)]
    if not ins: return None
    if ins[0] == {a, c}: return x*y % P
    return z*y % P if ins[0] == {a, b} else z*x % P

class Six:
    def __init__(S_, S, npair=None, levi=lambda pr: True, su3=True):
        S_.S = S; prs = pairings(S)
        prs.sort(key=lambda p: len(gluons(p)))
        S_.prs = prs[:5]; S_.levi = levi
        S_.signs()
        S_.build()
    def comp_sign(S_, pr): return order_sign(pairing_T(S_.S, pr)+(S_.S,))
    def ev(S_, k, pr, nu):
        x = S_.comp_sign(pr)
        for t in pairing_T(S_.S, pr): x = x*gam(k, t, nu) % P
        return x % P
    def cubic(S_, k, pr, nu):
        """components as linear functionals of the four numbers defining the superamplitude"""
        T = pairing_T(S_.S, pr); pol = [S_.comp_sign(pr)]
        for t in T:
            a, b = gam(k, t, nu[0]), gam(k, t, nu[1]); new = [0]*(len(pol)+1)
            for i, c in enumerate(pol): new[i] = (new[i]+c*a) % P; new[i+1] = (new[i+1]+c*b) % P
            pol = new
        return pol
    def signs(S_):
        """relative signs of the three-particle residues, read off on each pole"""
        S_.sg = {}
        for A in CH:
            if fourpt(S_.S, A) is None: continue           # three like multiplets: no exchange possible
            B = tuple(l for l in ((A[2]+i-1) % 6+1 for i in range(1, 4)))
            k = kin3pole(A); nu = om(k, A); ref = None
            for pr in S_.prs:
                fl, fr = side_factor(k, A, pr), side_factor(k, B, pr); e = S_.ev(k, pr, nu)
                if fl is None or fr is None: assert e == 0, (A, pr); continue
                r = e*inv(fl*fr) % P
                if ref is None: ref = r
                q = r*inv(ref) % P; assert q in (1, P-1), "residue is not a perfect factor"
                S_.sg[A, pr] = 1 if q == 1 else -1
        # signs between channels: the two-derivative (sixteen-supercharge) amplitude must be reproduced
        S_.chan = {}
        for A in CH:
            B = tuple(l for l in ((A[2]+i-1) % 6+1 for i in range(1, 4)))
            pr = next((p for p in S_.prs if (A, p) in S_.sg), None)
            if pr is None: continue
            k = kin3pole(A); T4 = pairing_T(S_.S, pr)+(S_.S,)
            # residue at s_A=0 of the N=4 two-derivative component, through its cyclic decomposition
            r = sym_residue(k, T4, A)
            f = side_factor(k, A, pr)*side_factor(k, B, pr) % P
            x, y, _ = sab(k, A); u, v, _ = sab(k, B)
            q = r*inv(f) % P*x % P*y % P*u % P*v % P*S_.sg[A, pr] % P
            assert q in (1, P-1), "two-derivative residue mismatch"
            S_.chan[A] = 1 if q == 1 else -1
    def known(S_, k, pr):
        """three-particle pole terms: 5 columns (linear in f) + 3 columns (adj0^2, adj0 alt0, alt0^2)"""
        out = [0]*8
        for A in CH:
            if (A, pr) not in S_.sg: continue
            B = tuple(l for l in ((A[2]+i-1) % 6+1 for i in range(1, 4)))
            c = S_.sg[A, pr]*S_.chan[A]*side_factor(k, A, pr) % P*side_factor(k, B, pr) % P*inv(k.s(*A)) % P
            x, y, _ = sab(k, A); u, v, _ = sab(k, B); kl, kr = fourpt(S_.S, A), fourpt(S_.S, B)
            if kl is None or kr is None: raise ValueError
            iL, iR = inv(x*y), inv(u*v)
            for i, w in enumerate(fvec(kl, x, y)): out[i] = (out[i]-c*w % P*iR) % P
            for i, w in enumerate(fvec(kr, u, v)): out[i] = (out[i]-c*w % P*iL) % P
            out[5+FAC0[kl]+FAC0[kr]] = (out[5+FAC0[kl]+FAC0[kr]]+c) % P
        return out
    def poly(S_, k, pr):
        """all allowed numerators over two-particle poles, plus contact terms"""
        v = {I: k.s(*I) for I in PLANAR}; g = gluons(pr); lev = S_.levi(pr); out = []
        E = [k.eps(*e) for e in EPS5] if lev else []
        for m in range(len(g)+1):
            for sub in combinations(g, m):
                if any(set(a) & set(b) for a, b in combinations(sub, 2)): continue
                d = 1
                for x in sub: d = d*inv(v[x]) % P
                vv = [v[I] for I in PLANAR if I not in sub]
                out += [d*x % P for x in monos(vv, 3+m)]
                if E: mm = monos(vv, 1+m); out += [d*e % P*x % P for e in E for x in mm]
        return out
    def build(S_):
        k = kin(6); S_.sizes = [len(S_.poly(k, p)) for p in S_.prs]; S_.off = np.cumsum([0]+S_.sizes); S_.n = int(S_.off[-1])
    def equation(S_):
        k = kin(6); nu = nubasis(k)
        M = np.array([S_.cubic(k, p, nu) for p in S_.prs], dtype=object).T
        rows = []
        for w in null(M):
            row = []; t = [0]*8
            for c, p in zip(w, S_.prs):
                row += [c*x % P for x in S_.poly(k, p)]
                t = [(a+c*b) % P for a, b in zip(t, S_.known(k, p))]
            rows.append(row+t)
        return rows
    def solve(S_, extra=25):
        rows = []
        while len(rows) < S_.n+8+extra: rows += S_.equation()
        S_.rowsM = rows
        R, r = nmod_mat(len(rows), S_.n+8, [int(x) for row in rows for x in row], P).rref()
        S_.rank = r; rel = []
        for i in range(r):
            if all(int(R[i, j]) == 0 for j in range(S_.n)) : rel.append([int(R[i, j]) for j in range(S_.n, S_.n+8)])
        S_.rel = rel
        return rel

def kin3pole(A):
    """random momenta with s_A = 0 (A three consecutive legs): built from P_A = r t"""
    while True:
        la = [(rnd(), rnd()) for _ in range(6)]; lt = [(rnd(), rnd()) for _ in range(6)]; r, t = (rnd(), rnd()), (rnd(), rnd())
        for side, sg in ((A, 1), (tuple(l for l in L6 if l not in A), -1)):
            a, b, c = [l-1 for l in side]; d = (la[a][0]*la[b][1]-la[a][1]*la[b][0]) % P
            T = [[(sg*r[i]*t[j]-la[c][i]*lt[c][j]) % P for j in (0, 1)] for i in (0, 1)]; q = inv(d)
            lt[a] = tuple((T[0][j]*la[b][1]-T[1][j]*la[b][0])*q % P for j in (0, 1))
            lt[b] = tuple((la[a][0]*T[1][j]-la[a][1]*T[0][j])*q % P for j in (0, 1))
        k = Kin(la, lt); assert k.s(*A) == 0
        return k
def sym_res(k, A):
    """residue at s_A=0 of the two-derivative Z1"""
    s = k.s
    if set(A) in ({2,3,4}, {5,6,1}): return -s(2,4)*inv(s(3,4)) % P
    if set(A) in ({3,4,5}, {6,1,2}): return -s(3,5)*inv(s(3,4)) % P
    return 0
def sym_residue(k, T4, A):
    nu = nubasis(k)
    B = np.array([quartic(k, shiftT(Z1T, r), nu) for r in range(5)], dtype=object).T
    Q = np.array([[x] for x in quartic(k, T4, nu)], dtype=object)
    R, piv = rref(np.concatenate([B, Q], axis=1)); assert piv == list(range(5))
    return sum(int(R[r, 5])*sym_res(k.cyc(r), tuple((l-1-r) % 6+1 for l in A)) for r in range(5)) % P

NAMES = FN+["adj0*adj0", "adj0*alt0", "alt0*alt0"]
def show(rel): return ["0 = "+" + ".join(f"({rat(c)}) {n}" for c, n in zip(r, NAMES) if c) for r in rel] or "none"

if __name__ == "__main__":
    random.seed(7)
    for arg in sys.argv[1:] or ["356", "123"]:
        S = tuple(int(c) for c in arg)
        z1 = next(pr for pr in pairings(S) if set(map(frozenset, pr)) == {frozenset((1,5)), frozenset((2,6)), frozenset((3,4))})
        for name, lev in (("Levi-Civita allowed everywhere", lambda p: True), ("no Levi-Civita term in Z1", lambda p, z=z1: p != z),
                          ("no Levi-Civita term in any of the five components", lambda p: False)):
            t0 = time.time(); X = Six(S, levi=lev); assert z1 in X.prs
            print(f"M legs {S}: {name}: {X.n} numerators; relations:", show(X.solve()), f"[{time.time()-t0:.0f}s]", flush=True)
