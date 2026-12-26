"""Sixteen supercharges: rebuild Z1 as in arXiv 2601.11705 eqs (3.10)-(3.21) and find the
relations between four-point coefficients, with and without Levi-Civita terms. Gauge coupling g=1."""
import sys
from itertools import combinations_with_replacement as cwr
import numpy as np
from ff import *

def monos(vals, d):
    out = []
    for c in cwr(range(len(vals)), d):
        x = 1
        for i in c: x = x*vals[i] % P
        out.append(x)
    return out

def cyc5(d):
    """cyclic classes of degree-d monomials in s12,s23,s34,s45,s51"""
    seen = {}
    for c in cwr(range(5), d):
        rep = min(tuple(sorted((i+r) % 5 for i in c)) for r in range(5))
        seen.setdefault(rep, set()).add(c)
    return [sorted(v) for v in seen.values()] if d >= 0 else []

def cyceval(s5, d):
    out = []
    for cl in cyc5(d):
        t = 0
        for c in cl:
            x = 1
            for i in c: x = x*s5[i] % P
            t += x
        out.append(t % P)
    return out

def fbasis(k):
    """f_k = sum a_{k,q} s^(k-q) u^q with a_{k,q}=a_{k,k-q}: list of q"""
    return list(range(k//2+1))
def feval(k, s, u):
    out = []
    for q in fbasis(k):
        t = pow(s, k-q, P)*pow(u, q, P) % P
        if 2*q != k: t += pow(s, q, P)*pow(u, k-q, P)
        out.append(t % P)
    return out

EPS5 = [(1,2,3,4), (1,2,3,5), (1,2,4,5), (1,3,4,5), (2,3,4,5)]
PLANAR = [(1,2),(2,3),(3,4),(4,5),(5,6),(1,6),(1,2,3),(2,3,4),(3,4,5)]
Z1T = ((1,2,3), (1,4,6), (2,4,5), (3,5,6))     # legs carrying flavour 1,2,3,4 in Z1

def gam(k, T, nu): i, j, l = T; return (k.a(i,j)*nu[l-1] - k.a(i,l)*nu[j-1] + k.a(j,l)*nu[i-1]) % P

def nubasis(k):
    """two vectors spanning ker(lambda-tilde) modulo lambda"""
    N = null(np.array([[t[c] for t in k.lt] for c in (0,1)], dtype=object))
    La = [[l[c] for l in k.la] for c in (0,1)]
    out = []
    for v in N:
        if rank(np.array(La+out+[v], dtype=object)) == 3+len(out): out.append(v)
        if len(out) == 2: return out

def perm_sign(p):
    return -1 if sum(p[i] > p[j] for i in range(len(p)) for j in range(i+1, len(p))) % 2 else 1

def order_sign(T):
    """sign from regrouping per-leg derivatives (flavours increasing) into per-flavour ones"""
    seq = [(f, l) for l in range(1, 7) for f in range(4) if l in T[f]]
    return perm_sign(seq)

def quartic(k, T, nu):
    """coefficients of prod_f Gamma_{T_f}(x nu1 + y nu2) as a quartic in (x,y)"""
    pol = [order_sign(T)]
    for t in T:
        a, b = gam(k, t, nu[0]), gam(k, t, nu[1])
        new = [0]*(len(pol)+1)
        for i, c in enumerate(pol): new[i] = (new[i]+c*a) % P; new[i+1] = (new[i+1]+c*b) % P
        pol = new
    return pol

def shiftT(T, r): return tuple(tuple(sorted((l-1+r) % 6+1 for l in t)) for t in T)

def ward(k):
    """weights c_i with sum_i c_i Z_i = 0, where Z_i(p1..p6)=Z1(p_i,p_{i+1},...)"""
    nu = nubasis(k)
    M = [quartic(k, shiftT(Z1T, r), nu) for r in range(6)]
    v = null(np.array(M, dtype=object).T); assert len(v) == 1
    return v[0]

def sym(k):
    s = k.s
    return (inv(s(3,4)) - s(2,4)*inv(s(3,4)*s(2,3,4)) - s(3,5)*inv(s(3,4)*s(3,4,5))) % P

class Sys:
    def __init__(S, k, levi):
        S.k, S.levi = k, levi
        S.nV, S.nQ = len(cyc5(k+2)), len(cyc5(k))
        S.na = len(fbasis(k))
        S.quad = [(i, k-2-i) for i in range((k-2)//2+1)] if k >= 2 else []
        S.quadn = [(i, qi, j, qj) for i, j in S.quad for qi in fbasis(i) for qj in fbasis(j) if (i, qi) <= (j, qj)]
        S.nG = len(S.gbasis(kin(6))); S.nC = len(S.cbasis(kin(6)))
        S.off = np.cumsum([0, S.nV+S.nQ, S.nG, S.nC, S.na, len(S.quadn)])
        S.n = S.off[-1]
    def row(S, five=None, G=None, C=None, a=None, q=None):
        r = [0]*S.n
        for x, o in zip((five, G, C, a, q), S.off):
            if x is not None: r[o:o+len(x)] = [y % P for y in x]
        return r
    def gbasis(S, k):
        five = [k.s(1,2), k.s(1,6), k.s(5,6), k.s(2,3,4), k.s(3,4,5)]
        lin = [k.s(1,2,3), k.s(2,3), k.s(4,5)]
        out = []
        for d, pre in ((S.k+2, 1), (S.k, k.eps(1,2,5,6))):
            m0 = monos(five, d); m1 = monos(five, d-1) if d >= 1 else []
            out += [pre*x % P for x in m0] + [pre*l % P*x % P for l in lin for x in m1]
        return out
    def cbasis(S, k, d=None):
        d = S.k+1 if d is None else d
        v = [k.s(*I) for I in PLANAR]
        out = monos(v, d)
        S.neven = len(out)
        if S.levi and d >= 2:
            m = monos(v, d-2)
            out += [k.eps(*e)*x % P for e in EPS5 for x in m]
        return out
    def fq(S, x, y):
        """coefficients of the products a_i a_j in f(x) f(y)"""
        d = {}
        for i in range(S.k-1):
            j = S.k-2-i
            for qi, u in zip(fbasis(i), feval(i, *x)):
                for qj, w in zip(fbasis(j), feval(j, *y)):
                    key = tuple(sorted(((i, qi), (j, qj))))
                    d[key] = (d.get(key, 0)+u*w) % P
        return [d.get(((i, qi), (j, qj)), 0) for i, qi, j, qj in S.quadn]
    def zrow(S, k, w=1):
        s = k.s; i34 = inv(s(3,4)); i234 = inv(s(2,3,4)); i345 = inv(s(3,4,5))
        a = [0]*S.na
        for c, x in ((s(1,6)*s(2,4) % P*s(5,6) % P*i34 % P*i234, (s(1,6), s(5,6))),
                     (s(1,2)*s(1,6) % P*s(3,5) % P*i34 % P*i345, (s(1,2), s(1,6))),
                     (s(2,3)*s(2,4) % P*i234, (s(2,3), s(3,4))),
                     (s(3,5)*s(4,5) % P*i345, (s(3,4), s(4,5)))):
            for i, y in enumerate(feval(S.k, *x)): a[i] = (a[i]+c*y) % P
        q = [0]*len(S.quadn)
        if q:
            q1 = S.fq((s(2,3), s(3,4)), (s(1,6), s(5,6))); q2 = S.fq((s(3,4), s(4,5)), (s(1,2), s(1,6)))
            c1 = -s(1,6)*s(2,3) % P*s(2,4) % P*s(5,6) % P*i234 % P
            c2 = -s(1,2)*s(1,6) % P*s(3,5) % P*s(4,5) % P*i345 % P
            q = [(c1*x+c2*y) % P for x, y in zip(q1, q2)]
        G = [x*i34 % P for x in S.gbasis(k)]
        r = S.row(None, G, S.cbasis(k), a, q)
        return np.array(r, dtype=np.int64)*w % P
    def five(S, s5, e):
        """V5 - e/2 Q5"""
        h = -e*inv(2) % P
        return cyceval(s5, S.k+2) + [h*x % P for x in cyceval(s5, S.k)]
    def eqs(S):
        rows = []
        for _ in range(S.nV+S.nQ+5):                       # five points, <15>=0
            k = kin(5, par_a=(1,5))
            s5 = [k.s(1,2), k.s(2,3), k.s(3,4), k.s(4,5), k.s(1,5)]
            c = k.a(2,3)*k.a(3,4) % P*k.a(4,5) % P*pow(k.b(3,4), 2, P) % P*inv(k.a(2,5)) % P
            rows.append(S.row(S.five(s5, k.eps(1,2,3,4)), a=[c*x for x in feval(S.k, k.s(3,4), k.s(2,3))]))
        for m in range(2*S.nG+20):                         # pole at s34, both branches
            br = m % 2
            k = kin(6, par_b=(3,4)) if br == 0 else kin(6, par_a=(3,4))
            s = k.s; pre = (s(2,4)*inv(s(2,3,4)) + s(3,5)*inv(s(3,4,5)) - 1) % P
            s5 = [s(5,6), s(1,6), s(1,2), s(2,3,4), s(3,4,5)]
            e = k.eps(1,2,5,6)*(1 if br == 0 else -1)
            f5 = [pre*x % P for x in S.five(s5, e)]
            a = [0]*S.na
            for c, x in ((s(1,6)*s(2,4) % P*s(5,6) % P*inv(s(2,3,4)), (s(1,6), s(5,6))),
                         (s(1,2)*s(1,6) % P*s(3,5) % P*inv(s(3,4,5)), (s(1,2), s(1,6)))):
                for i, y in enumerate(feval(S.k, *x)): a[i] = (a[i]+c*y) % P
            rows.append(S.row(f5, S.gbasis(k), a=a))
        for _ in range(S.nC+15):                           # Ward identity
            k = kin(6); c = ward(k); t = np.zeros(S.n, dtype=np.int64)
            for r in range(6): t = (t + S.zrow(k.cyc(r), c[r])) % P
            rows.append([int(x) for x in t])
        return np.array(rows, dtype=np.int64)
    def names(S):
        A = [f"a{S.k}{q}" for q in fbasis(S.k)]
        return A + [f"a{i}{qi}*a{j}{qj}" for i, qi, j, qj in S.quadn]
    def solve(S):
        S.sol = null(S.eqs()); tail = S.off[3]
        T = np.array([v[tail:] for v in S.sol], dtype=np.int64)
        S.reduced, S.piv = rref(T) if len(T) else (T, [])
        return S.sol

def relations(S):
    """linear relations among (a_k, products), a_k eliminated first"""
    T = np.array([v[S.off[3]:] for v in S.sol], dtype=np.int64)
    N = null(T)
    R, piv = rref(np.array(N, dtype=np.int64)) if N else ([], [])
    n = S.names()
    return ["0 = " + " + ".join(f"({rat(c)}) {n[i]}" for i, c in enumerate(r) if c) for r in R]

if __name__ == "__main__":
    random.seed(1)
    k = kin(6); c = ward(k)
    print("two-derivative theory obeys the Ward identity:", sum(ci*sym(k.cyc(r)) for r, ci in enumerate(c)) % P == 0)
    for K in range(int(sys.argv[1]) if len(sys.argv) > 1 else 3):
        for levi in (True, False):
            S = Sys(K, levi); S.solve()
            print(f"k={K} Levi-Civita allowed={levi}: unknowns {S.n}, solutions {len(S.sol)}; relations:", relations(S) or "none", flush=True)
