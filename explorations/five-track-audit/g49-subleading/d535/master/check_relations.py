"""All short exact linear relations between the massive-Ramond rows A, Abar and the other weight-six rows, over Q.

A    = coefficient of c* c g_{00} mu_0 wb_1   (row gamma c c* mu Wbar)
Abar = coefficient of c* c g_{10} mub_0 w_0   (row gamma c c* mubar W)
"""
from rows import *
import itertools
K, ck, C, cc, D = table(); nK = len(K)
dK = [delta_exact(x) for x in K]
def mono(*ns):
    x = one
    for n in ns: x = mul(x, V(*n))
    (k, c), = x.items(); return k, small(c, 1)
def func(*ns):
    """row functional: coefficient of the ordered monomial ns in delta(K_j), j=1..92"""
    k, c = mono(*ns); return [d.get(k, Q(0)) / c for d in dK]
def comb(*t):
    r = [Q(0)] * nK
    for c, v in t: r = [a + Q(c) * b for a, b in zip(r, v)]
    return r
zero = [Q(0)] * nK
c, cs = ('c',), ('*', 'c')
A = func(cs, c, ('g', 0, 0), ('mu', 0), ('wb', 1))
Ab = func(cs, c, ('g', 1, 0), ('mub', 0), ('w', 0))
# g1, g2: coefficients of the generators u1 = c* c (w0 wb1 - w1 wb0), u2 = c* c g_{aA} la*_{aA}
def coef(*ns):
    k, s = mono(*ns); return [Q(x.get(k, 0), s) for x in K]
g1 = coef(cs, c, ('w', 0), ('wb', 1)); g2 = coef(cs, c, ('g', 0, 0), ('*', 'la', 0, 0))
# partner rows, as explicit monomial coefficients
X = func(('*', 'w', 0), c, ('w', 0), ('w', 0), ('wb', 1))                # all-active W^2 gauge row
Xb = func(('*', 'wb', 1), c, ('wb', 1), ('wb', 1), ('w', 0))
Ff = func(('*', 'w', 0), c, ('F', 0, 0), ('w', 1))                       # photon-linear gauge row
Dd = func(('*', 'w', 0), c, ('D', 0, 0), ('w', 1))
L = func(('*', 'la', 1, 0), ('*', 'w', 0), c, ('w', 0), ('g', 1, 0))     # la* w* c w gamma
Lb = func(('*', 'la', 0, 0), ('*', 'wb', 1), c, ('wb', 1), ('g', 0, 0))
H = func(('*', 'X', 0, 1), cs, c, ('g', 0, 2), ('g', 1, 3))              # chi* c* c gamma gamma
Lm = func(('*', 'la', 0, 1), ('*', 'mu', 0), c, ('mu', 0), ('g', 0, 1))
Lmb = func(('*', 'la', 0, 1), ('*', 'mub', 0), c, ('mub', 0), ('g', 0, 1))
def show(n, v):
    print(f"  {n:5s} =", " ".join(f"{x:+}*[{ck[i]}]" for i, x in enumerate(v) if x))
for n, v in (("A", A), ("Abar", Ab), ("g1", g1), ("g2", g2), ("X", X), ("Xb", Xb), ("Ff", Ff), ("Dd", Dd), ("L", L), ("Lb", Lb), ("H", H), ("Lm", Lm), ("Lmb", Lmb)): show(n, v)
def solve(target, parts):
    """unique coefficients of target in span(parts), or None"""
    M = flint.fmpq_mat([[flint.fmpq(p[i].numerator, p[i].denominator) for p in parts] for i in range(nK)])
    if M.rank() < len(parts): return None
    MA = flint.fmpq_mat([[flint.fmpq(p[i].numerator, p[i].denominator) for p in parts + [target]] for i in range(nK)])
    if MA.rank() > len(parts): return None
    R_, _ = MA.rref(); return [Q(int(R_[i, len(parts)].p), int(R_[i, len(parts)].q)) for i in range(len(parts))]
if __name__ == "__main__":
    for nm_, t in (("A", A), ("Abar", Ab)): print(nm_, "in (g1,g2):", *map(str, solve(t, [g1, g2])))
    print("-- named relations")
    for nm_, t, ps in (("Abar", Ab, [("X", X), ("L", L)]), ("A", A, [("Xb", Xb), ("Lb", Lb)]),
                       ("Abar-A", comb((1, Ab), (-1, A)), [("H", H)]), ("Abar+A", comb((1, Ab), (1, A)), [("X", X), ("Ff", Ff)]), ("Abar", Ab, [("X", X), ("Ff", Ff), ("H", H)]), ("A", A, [("X", X), ("Ff", Ff), ("H", H)])):
        s = solve(t, [p for _, p in ps]); print("  ", nm_, "=", " ".join(f"{x:+}*{n}" for x, (n, _) in zip(s, ps))); assert s
    # exhaustive: which CONTENTS (all invariants of a content together, so basis independent) determine the rows?
    cont = defaultdict(list)
    for j in range(len(C)):
        v = [d.get(j, Q(0)) for d in D]
        if any(v): cont[cc[j]].append(v)
    p0 = 2147483629
    import numpy as np
    def red(v): return [x.numerator * pow(x.denominator, -1, p0) % p0 for x in v]
    cm = {l: [red(v) for v in vs] for l, vs in cont.items()}
    Ar, Br = red(A), red(Ab)
    def rk(vs): return flint.nmod_mat(len(vs), nK, [x for v in vs for x in v], p0).rank() if vs else 0
    excl = {cc[j] for j in range(len(C)) if cc[j] in ("c* c mu wb g", "c* c mub w g")}; assert len(excl) == 2
    labs = [l for l in cm if l not in excl]
    tests = {"A": [Ar], "Abar": [Br], "A+Abar": [[(a + b) % p0 for a, b in zip(Ar, Br)]], "Abar-A": [[(b - a) % p0 for a, b in zip(Ar, Br)]]}
    # fast prefilter: work modulo the span, by ranks of small matrices on the support
    for nm_, t in tests.items():
        one_ = [l for l in labs if rk(cm[l] + t) == rk(cm[l])]
        sup = set(i for i, x in enumerate(t[0]) if x)
        two = []
        supp = {l: {i for v in cm[l] for i, x in enumerate(v) if x} for l in labs}
        for a, b in itertools.combinations(labs, 2):
            if a in one_ or b in one_ or not sup <= supp[a] | supp[b]: continue
            vs = cm[a] + cm[b]
            if rk(vs + t) == rk(vs): two.append((a, b))
        print(f"{nm_}: single contents {one_}")
        print(f"      minimal pairs ({len(two)}):", *[f"{{{a} | {b}}}" for a, b in two], sep="\n        ")
        if nm_ == "Abar-A": assert "X* c* c g^2" in one_
        if nm_ == "Abar": assert not one_ and ("w* c w^2 wb", "la* w* c w g") in two or ("la* w* c w g", "w* c w^2 wb") in two
    print("PASS")
