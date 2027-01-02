"""Which light generators can a change of chart induce, and can the rows A, Abar feel it?  Exact (lifted from 2^61-1)."""
from check_relations import *
def names(k): return [n for i, n in enumerate(B) for _ in range(k[0][i])] + [n for i, n in enumerate(F) if k[1] >> i & 1]
base = lambda n: n[1] if n[0] == '*' else n[0]
def ngam(x): return sum(n[0] == 'g' for n in names(next(iter(x))))
def nmix(x): return sum(base(n) in ('w', 'wb', 'mu', 'mub') for n in names(next(iter(x))))
# --- 1. lower weights: nothing with a gamma and two mixed strings below weight six
print("generators of ghost number -1 by weight (gamma>=1 and mixed>=2 in brackets):")
for w2 in range(2, 12):
    s, cs_ = space(w2, -1)
    hit = [label(c_) for x, c_ in zip(s, cs_) if ngam(x) and nmix(x) >= 2]
    print(f"   weight {w2/2}: {len(s)} ({len(hit)})", sorted(set(map(label, cs_)))[:20]); assert not hit
# weight-four generators: those that keep S4 fixed are themselves exact, so they only rotate S6 by exact terms
K4, c4 = space(8, -1); d4 = [delta(x) for x in K4]; K42, _ = space(8, -2)
ker = len(K4) - rank(d4); print("   weight-4 generators preserving S4:", ker, " exact ones:", rank([delta(x) for x in K42]) if K42 else 0)
W4KER = ker
# --- 2. the mixed upper section (filling radius R): every generator has gamma>=1 and mixed>=2
cls = {"gamma>=1, mixed>=2 (upper [Lam,W;.] and [Lam,mu;.])": [i for i, x in enumerate(K) if ngam(x) and nmix(x) >= 2],
       "gamma>=1, mixed=0 (pure upper [Lam;.] section)": [i for i, x in enumerate(K) if ngam(x) and nmix(x) == 0],
       "gamma=0, mixed>=2 (lower open-string stubs/PCOs)": [i for i, x in enumerate(K) if not ngam(x) and nmix(x) >= 2],
       "gamma=0, mixed=0": [i for i, x in enumerate(K) if not ngam(x) and nmix(x) == 0]}
assert sum(map(len, cls.values())) == 92
watch = {"A": A, "Abar": Ab, "X": X, "Ff": Ff, "L": L, "H": H}
mv = {}
for n, ii in cls.items():
    mv[n] = {w for w, v in watch.items() if any(v[i] for i in ii)}
    print(f"{n}: {len(ii)} generators; move {sorted(mv[n]) or 'none of A, Abar, X, Ff, L, H'}")
ks = list(cls); assert mv[ks[0]] == set()
print("   the", len(cls[ks[0]]), "generators an R change can induce:", "; ".join(sorted({ck[i] for i in cls[ks[0]]})))
assert [ck[i] for i in cls[ks[1]] if A[i] or Ab[i]] == ["c* la* c g"] and [ck[i] for i in cls[ks[2]] if A[i] or Ab[i]] == ["c* c w wb"]
# rows that DO feel R
fed = sorted({cc[j] for i in cls[ks[0]] for j in D[i]}); print("   rows that may depend on R:", len(fed), "contents, e.g.", fed[:12])
# --- 3. worldsheet twist Omega(-1)^{F_L}: w->wb, wb->-w, mu->i mub, mub->-i mu, la->i la, g->-i g, (D,F,c)->-(D,F,c), X->X
ph = {}; img = {}
for n in B + F:
    b = base(n); star = n[0] == '*'; rest = n[2:] if star else n[1:]
    sw = {'w': ('wb', 1), 'wb': ('w', -1), 'mu': ('mub', 1), 'mub': ('mu', -1)}.get(b)
    if sw: m = (('*', sw[0]) if star else (sw[0],)) + rest; sgn = sw[1]
    else: m = n; sgn = -1 if b in ('D', 'F', 'c') else 1
    p_ = 1 if b in ('mu', 'mub', 'la') else (-1 if b == 'g' else 0)
    img[n] = (m, sgn); ph[n] = -p_ if star else p_
def twist(x):
    r = {}
    for k, c_ in x.items():
        ns_ = names(k); y = one; s = 1; t = sum(ph[n] for n in ns_); assert t % 2 == 0
        for n in ns_: y = mul(y, V(*img[n][0])); s *= img[n][1]
        r = add_(r, y, c_ * s * (-1 if (t // 2) % 2 else 1))
    return r
assert twist(S0) == S0; print("twist is a symmetry of the leading action")
ev = {}
def p(x): return {k: v % P for k, v in x.items()}
for i, x in enumerate(K):
    t = twist(p(x)); ev[i] = 1 if t == p(x) else (-1 if t == {k: -v % P for k, v in x.items()} else 0)
u1 = ck.index("c* c w wb"); u2 = ck.index("c* la* c g"); print("   u1 is twist", ev[u1], "; u2 is twist", ev[u2]); assert (ev[u1], ev[u2]) == (1, -1)
# twist-even solutions: g2 = 0, so A = -(+)Abar and the c* c chi* gamma gamma row vanishes
even = []
for i, x in enumerate(K):
    y = add_(dict(zip(dK[i].keys(), [int(v.numerator) * inv(v.denominator) % P for v in dK[i].values()])), {})
    z = add_(y, twist(y)); even.append(z)
fa = lambda z, *m: (lambda kk: small(z.get(kk[0], 0), 4) * Q(1, 4) / kk[1])(mono(*m))
for z in even:
    a = fa(z, cs, c, ('g', 0, 0), ('mu', 0), ('wb', 1)); b = fa(z, cs, c, ('g', 1, 0), ('mub', 0), ('w', 0)); h = fa(z, ('*', 'X', 0, 1), cs, c, ('g', 0, 2), ('g', 1, 3))
    assert a == b and h == 0
print("   on twist-even solutions A = Abar (in this monomial order) and the chi* c* c gamma gamma row is zero")
# --- 4. the b-less contact generator c* (mub_A g_{aA}) eps^{ab} w_b and its conjugate
def parts(x, *m):
    """contribution of each (field, antifield) contraction of {S0, x} to the row m"""
    k, s = mono(*m); out = defaultdict(Fraction)
    for f in fields:
        st = anti[f]
        for a_, b_, sg in ((dr(S0, f), dl(x, st), 1), (dr(S0, st), dl(x, f), -1)):
            if a_ and b_:
                v = small(mul(a_, b_).get(k, 0), 4) * sg
                if v: out[("S/d" + "".join(map(str, f)) if sg == 1 else "S/d*" + "".join(map(str, f)))] += Q(v, 4) / s
    return dict(out)
for lab_, row_ in (("c* mub w g", (cs, c, ('g', 1, 0), ('mub', 0), ('w', 0))), ("c* mu wb g", (cs, c, ('g', 0, 0), ('mu', 0), ('wb', 1)))):
    i = ck.index(lab_); pr = parts(p(K[i]), *row_); print(f"contact generator [{lab_}] in its own row with one extra c:", {k: str(v) for k, v in pr.items()}, "sum", sum(pr.values()))
    assert len(pr) == 2 and sum(pr.values()) == 0
    print("      it does move:", "; ".join(f"{v:+} [{cc[j]}]" for j, v in D[i].items()))
# general statement: generators without c and c* both present cannot feed A
for i in range(nK):
    ns_ = names(next(iter(K[i])))
    if A[i] or Ab[i]: assert ('c',) in ns_ and ('*', 'c') in ns_
print("PASS")
