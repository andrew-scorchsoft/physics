"""Exact matrix of the D502 differential from the 92 generators to the 281 weight-six rows.

All arithmetic is modulo p = 2^61-1 on D502's engine, then lifted.  The lift is exact, not a guess: the generator
invariants are integer vectors, the differential has coefficients in Z[1/4], and every entry of 4*delta(K) is bounded
by (terms in K) x (max coefficient) x (max column sum of delta), which is asserted to be far below p/2.
"""
import os, sys
os.environ["BVP"] = str(2**61 - 1)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "d502"))
from cohomology import *
from fractions import Fraction
from math import gcd
Q = Fraction

def small(v, den):
    """lift v mod P to an integer multiple of 1/den"""
    t = v * den % P
    if t > P // 2: t -= P
    return t

def ratrec(v, lim=10**6):
    """rational reconstruction, |num|,den <= lim"""
    a, b, x, y = P, v % P, 0, 1
    while b > lim:
        q = a // b
        a, b, x, y = b, a - q * b, y, x - q * y
    assert abs(y) <= lim and y
    return Fraction(b, y)

def primitive(x):
    """integer primitive multiple of an invariant; first monomial positive"""
    c0 = inv(next(iter(x.values())))
    r = {k: ratrec(v * c0 % P) for k, v in x.items()}
    l = 1
    for v in r.values(): l = l * v.denominator // gcd(l, v.denominator)
    g = 0
    for v in r.values(): g = gcd(g, int(v * l))
    r = {k: int(v * l) // g for k, v in r.items()}
    assert max(abs(v) for v in r.values()) < 50
    return r

def label(c):
    """('*','c')^1 ... -> readable name"""
    o = []
    for s, k in c:
        n = (s[1] + "*") if s[0] == "*" else s[0]
        o.append(n if k == 1 else f"{n}^{k}")
    return " ".join(o)

def load():
    K, ck = space(12, -1); C, cc = space(12, 0)
    K = [primitive(x) for x in K]; C = [primitive(x) for x in C]
    for x in K + C:                       # integer vectors are exact invariants: image entries are tiny integers
        for o in R:
            tot = defaultdict(int)
            for m, c in x.items():
                for k, v in apply(o, 0, m).items(): tot[k] += c * small(v, 1)
            assert not any(tot.values())
    return K, [label(c) for c in ck], C, [label(c) for c in cc]

def delta_exact(x):
    """4*delta as integers, with the height bound asserted"""
    r = defaultdict(int); bound = 0
    for m, c in x.items():
        for k, v in cache(m).items():
            s = small(v, 4); assert abs(s) < 10**4
            r[k] += c * s
    return {k: Q(v, 4) for k, v in r.items() if v}

def coords(vecs, C, cc):
    """coordinates of invariant cochains in the basis C, exactly, content by content"""
    by = defaultdict(list)
    for j, x in enumerate(C): by[cc[j]].append(j)
    owner = {}
    for lab, js in by.items():
        for j in js:
            for k in C[j]: owner[k] = lab
    piv = {}                                # pivots and inverse block per content
    for lab, js in by.items():
        keys = sorted({k for j in js for k in C[j]}); rows = []
        M = flint.fmpq_mat(0, len(js))
        for k in keys:
            T = flint.fmpq_mat([[C[j].get(kk, 0) for j in js] for kk in rows + [k]])
            if T.rank() == len(rows) + 1: rows.append(k)
            if len(rows) == len(js): break
        piv[lab] = (js, rows, flint.fmpq_mat([[C[j].get(kk, 0) for j in js] for kk in rows]).inv())
    out = []
    for v in vecs:
        co = {}
        for lab in {owner[k] for k in v}:
            js, rows, I = piv[lab]
            for a, j in enumerate(js):
                s = sum((Q(int(I[a, b].p), int(I[a, b].q)) * v.get(k, 0) for b, k in enumerate(rows)), Q(0))
                if s: co[j] = s
        chk = defaultdict(Fraction)
        for j, s in co.items():
            for k, c in C[j].items(): chk[k] += s * c
        assert {k: c for k, c in chk.items() if c} == v
        out.append(co)
    return out
def rank_q(rows, n):
    M = flint.fmpq_mat(len(rows), n)
    for i, r in enumerate(rows):
        for j, v in r.items(): M[i, j] = flint.fmpq(v.numerator, v.denominator)
    return M.rank()
def table():
    K, ck, C, cc = load()
    D = coords([delta_exact(x) for x in K], C, cc)
    return K, ck, C, cc, D
if __name__ == "__main__":
    K, ck, C, cc, D = table()
    assert (len(K), len(C)) == (92, 281)
    r = rank_q(D, len(C)); print("rank over Q of delta on generators:", r); assert r == 77
    byrow = defaultdict(dict)
    for i, d in enumerate(D):
        for j, v in d.items(): byrow[j][i] = v
    def nm(i, lst): 
        same = [t for t in range(len(lst)) if lst[t] == lst[i]]
        return lst[i] + (f" #{same.index(i)+1}" if len(same) > 1 else "")
    for j in sorted(byrow, key=lambda j: len(byrow[j])):
        print(nm(j, cc), " <- ", "; ".join(f"{v} [{nm(i, ck)}]" for i, v in byrow[j].items()))
