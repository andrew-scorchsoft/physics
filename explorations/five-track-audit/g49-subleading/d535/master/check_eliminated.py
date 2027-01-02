"""The same relations after the auxiliary D is integrated out, which is what string disks with physical legs measure.

Tree-level elimination at first order in S6: put D* = 0 and D = D_cl(S4).  (Loop terms carry an explicit g and cannot
enter any row used here.)  Everything exact: values are lifted from p = 2^61-1 with small denominators.
"""
from check_relations import *
DN = [('D', 0, 0), ('D', 0, 1), ('D', 1, 1)]
bD = [bi[n] for n in DN]; ds = sum(1 << i for i, n in enumerate(F) if n[:2] == ('*', 'D'))
bds = [i for i, n in enumerate(B) if n[:2] == ('*', 'D')]
def nostar(x): return {k: v for k, v in x.items() if not k[1] & ds and not any(k[0][i] for i in bds)}
S4 = nostar(S0)
# dS4/dD_ab = M D + J
g = [dl(S4, n) for n in DN]
Mx = flint.nmod_mat(3, 3, P); J = []
for i, x in enumerate(g):
    j = {}
    for k, v in x.items():
        e_ = [k[0][b] for b in bD]
        if sum(e_) == 1 and sum(k[0]) == 1 and not k[1]: Mx[i, e_.index(1)] = v
        else: assert sum(e_) == 0; j[k] = v
    J.append(j)
Mi = Mx.inv(); Dcl = []
for i in range(3):
    r = {}
    for j in range(3): r = add_(r, J[j], -int(Mi[i, j]))
    Dcl.append(r)
def sub(x):
    """D -> Dcl, D* -> 0"""
    r = {}
    for k, v in nostar(x).items():
        b = list(k[0]); es = [b[i] for i in bD]
        for i in bD: b[i] = 0
        t = {(tuple(b), k[1]): v}
        for e_, d in zip(es, Dcl):
            for _ in range(e_): t = mul(d, t)          # Dcl is even
        r = add_(r, t)
    return r
S4r = sub(S0)
for i, x in enumerate(g): assert not sub(x)
def modp(x): return {k: int(v.numerator) * inv(v.denominator) % P for k, v in x.items()}
red = [sub(modp(d)) for d in dK]
def rfunc(*ns):
    k, s = mono(*ns); return [ratrec(d.get(k, 0)) / s for d in red]
rX = rfunc(('*', 'w', 0), c, ('w', 0), ('w', 0), ('wb', 1)); rF = rfunc(('*', 'w', 0), c, ('F', 0, 0), ('w', 1))
rL = rfunc(('*', 'la', 1, 0), ('*', 'w', 0), c, ('w', 0), ('g', 1, 0)); rL2 = rfunc(('*', 'la', 0, 0), ('*', 'w', 0), c, ('w', 0), ('g', 0, 0))
rA = rfunc(cs, c, ('g', 0, 0), ('mu', 0), ('wb', 1)); rAb = rfunc(cs, c, ('g', 1, 0), ('mub', 0), ('w', 0))
rH = rfunc(('*', 'X', 0, 1), cs, c, ('g', 0, 2), ('g', 1, 3))
rP = rfunc(('*', 'w', 0), c, ('w', 0), ('X', 0, 1), ('X', 2, 3))         # w* c w chi chi
rM = rfunc(('*', 'w', 0), c, ('la', 0, 0), ('mu', 0))                     # w* c la mu
rXb = rfunc(('*', 'wb', 1), c, ('wb', 1), ('wb', 1), ('w', 0))
rFb = rfunc(('*', 'wb', 1), c, ('F', 1, 1), ('wb', 0)) 
if __name__ == "__main__":
    for n, v in (("X", rX), ("Xb", rXb), ("F", rF), ("Fb", rFb), ("L", rL), ("L2", rL2), ("P", rP), ("M", rM), ("A", rA), ("Abar", rAb), ("H", rH)): show(n, v)
    gt = [Q(1) if l == "w* wb* c" else Q(0) for l in ck]
    # reduced leading action, the pieces that fix normalisations
    def cf(x, *ns):
        k, s = mono(*ns); return ratrec(x.get(k, 0)) / s
    fF = cf(S4r, ('F', 0, 0), ('w', 1), ('wb', 1)); q = cf(S4r, ('w', 0), ('w', 0), ('wb', 1), ('wb', 1)); q2 = cf(S4r, ('w', 0), ('w', 1), ('wb', 0), ('wb', 1))
    lead = cf(S4r, ('*', 'w', 0), c, ('w', 0)); xx = cf(S4r, ('w', 0), ('wb', 1), ('X', 0, 1), ('X', 2, 3)); fl = cf(S4r, ('la', 0, 0), ('mu', 0), ('wb', 1))
    print("reduced S4: F00 w1 wb1:", fF, "  (w0 wb1)^2:", q, "  w0 w1 wb0 wb1:", q2, "  w* c w:", lead, "  w0 wb1 X01 X23:", xx, " la mu wb:", fl)
    # trivial-symmetry direction: delta(c w* wb*) gives c w*_a dS/dwb_a ; with dS/dwb_1 containing 2 q w0^2 wb1 and fF F00 w1
    print("-- relations after elimination")
    for nm_, t, ps in (("Abar+A", comb((1, rAb), (1, rA)), [("X", rX), ("F", rF)]), ("Abar+A", comb((1, rAb), (1, rA)), [("X", rX), ("M", rM)]),
                       ("Abar", rAb, [("X", rX), ("F", rF), ("H", rH)]), ("Abar-A", comb((1, rAb), (-1, rA)), [("H", rH)]), ("Abar", rAb, [("X", rX), ("L", rL), ("F", rF)]),
                       ("Xb", rXb, [("X", rX)])):
        s = solve(t, [p for _, p in ps]); print("  ", nm_, "=", None if s is None else " ".join(f"{x:+}*{n}" for x, (n, _) in zip(s, ps)))
    assert comb((1, rAb), (1, rA), (2, rX), (Q(1, 2), rF)) == zero and comb((1, rAb), (-1, rA), (1, rH)) == zero and comb((1, rAb), (1, rX), (1, rL)) == zero
    print("PASS")
