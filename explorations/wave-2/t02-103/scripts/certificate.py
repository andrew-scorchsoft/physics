"""Check a saved solution at fresh momenta, using the older evaluation code (n4.py, n3.py), not the code that found it.
The amplitude is Z1 = (sixteen-supercharge form with free numbers) minus twice a sum of twelve-supercharge
local terms, chosen so that the total Z1 has no Levi-Civita term. Usage: certificate.py file.npz [points]
The last line says whether the sixteen-supercharge part has reflection symmetry. The solutions in ../data don't have it."""
import big; big.use_small_prime()
import sys
from n3 import dterm, drop
from higher3 import wardx
from n4 import *
def load(f):
    d = np.load(f); return {k: d[k] for k in d.files}
class Sol:
    def __init__(o, d):
        o.K, o.lab = int(d["K"]), int(d["lab"]); K = o.K; o.S = S = Sys.__new__(Sys); S.k = K; S.levi = False
        o.n5 = len(cyc5(K+2))+len(cyc5(K)); m = d["main"]; o.five = [int(x) for x in m[:o.n5]]; S.nV, S.nQ = len(cyc5(K+2)), len(cyc5(K))
        o.nG = len(monos([1]*5, K+2))+3*len(monos([1]*5, K+1)); o.G = [int(x) for x in m[o.n5:o.n5+o.nG]]; o.C = [int(x) for x in m[o.n5+o.nG:]]
        o.sel = [int(x) for x in d["sel"]]; o.w = [int(x) for x in d["seeds"]]; o.a = [int(x) for x in d["a"]]
    def fv(o, x, y): return sum(c*t for c, t in zip(o.a, feval(o.K, x, y))) % P
    def even(o, k):
        s = k.s; i34, i234, i345 = inv(s(3,4)), inv(s(2,3,4)), inv(s(3,4,5))
        r = s(1,6)*s(2,4) % P*s(5,6) % P*i34 % P*i234 % P*o.fv(s(1,6), s(5,6)) + s(1,2)*s(1,6) % P*s(3,5) % P*i34 % P*i345 % P*o.fv(s(1,2), s(1,6)) \
          + s(2,3)*s(2,4) % P*i234 % P*o.fv(s(2,3), s(3,4)) + s(3,5)*s(4,5) % P*i345 % P*o.fv(s(3,4), s(4,5))
        return (r + sum(c*x for c, x in zip(o.G, o.g(k)))*i34 + sum(c*x for c, x in zip(o.C, monos([s(*I) for I in PLANAR], o.K+1)) if c)) % P
    def g(o, k): return o.S.gbasis(k)[:o.nG]
    def local(o, k):
        """Z1 component of the twelve-supercharge local terms"""
        if not o.lab: return 0
        T, Sm = drop(o.lab); d = dterm(k, Sm, [T])[0]; v = [k.s(*I) for I in PLANAR]; sd = monos(v, o.K-2)
        if o.K >= 4: sd += [k.eps(*e)*x % P for e in EPS5 for x in monos(v, o.K-4)]
        n = len(sd); return sum(c*d[i//n] % P*sd[i % n] for c, i in zip(o.w, o.sel)) % P
    def n4part(o, k): return (o.even(k)+o.local(k)-o.local(k.swap())) % P      # sixteen-supercharge amplitude
def check(o, pts):
    ward_ok = tot = True
    for j in range(3*pts):                                     # generic points, then legs 1 and 4 collinear in either way
        k = kin(6) if j < pts else kin(6, par_b=(1,4)) if j < 2*pts else kin(6, par_a=(1,4)); c = wardx(k); ward_ok &= sum(ci*o.n4part(k.cyc(r)) for r, ci in enumerate(c)) % P == 0
        z = lambda q: (o.n4part(q)-2*o.local(q)) % P           # total Z1
        tot &= z(k) == z(k.swap())
    pole = True; S = o.S; h = lambda s5, e: sum(c*x for c, x in zip(o.five, S.five(s5, e))) % P
    for m in range(pts):                                       # five-point amplitude on its own pole, and as the residue at s34 = 0
        k = kin(5, par_a=(1, 5)); s5 = [k.s(1,2), k.s(2,3), k.s(3,4), k.s(4,5), k.s(1,5)]; c = k.a(2,3)*k.a(3,4) % P*k.a(4,5) % P*pow(k.b(3,4), 2, P) % P*inv(k.a(2,5)) % P
        pole &= (h(s5, k.eps(1,2,3,4))+c*o.fv(k.s(3,4), k.s(2,3))) % P == 0
        br = m % 2; k = kin(6, par_b=(3,4)) if br == 0 else kin(6, par_a=(3,4)); s = k.s; pre = (s(2,4)*inv(s(2,3,4))+s(3,5)*inv(s(3,4,5))-1) % P
        r = pre*h([s(5,6), s(1,6), s(1,2), s(2,3,4), s(3,4,5)], k.eps(1,2,5,6)*(1 if br == 0 else -1)) + sum(c*x for c, x in zip(o.G, o.g(k)))
        r += s(1,6)*s(2,4) % P*s(5,6) % P*inv(s(2,3,4)) % P*o.fv(s(1,6), s(5,6)) + s(1,2)*s(1,6) % P*s(3,5) % P*inv(s(3,4,5)) % P*o.fv(s(1,2), s(1,6)); pole &= r % P == 0
    return ward_ok, tot, pole
def mirror(o, pts):
    """reflection: Z1 at the reversed momenta must equal the component with reversed labels, which supersymmetry gets from the six cyclic images"""
    ok = True; Ts = [shiftT(Z1T, r) for r in range(6)]+[tuple(tuple(sorted(7-l for l in t)) for t in Z1T)]
    for _ in range(pts):
        k = kin(6); nu = nubasis(k); v = null(np.array([quartic(k, T, nu) for T in Ts], dtype=object).T); c = [rnd() for _ in v]
        z = [o.n4part(k.cyc(r)) for r in range(6)]+[o.n4part(Kin(k.la[::-1], k.lt[::-1]))]
        ok &= sum(a*sum(x*y for x, y in zip(n, z)) for a, n in zip(c, v)) % P == 0
    return ok
if __name__ == "__main__":
    random.seed(987); o = Sol(load(sys.argv[1])); print("K", o.K, "label dropped", o.lab, "four-gluon numbers", o.a)
    print("Ward identity, no Levi-Civita term in total Z1, poles:", *check(o, int(sys.argv[2]) if len(sys.argv) > 2 else 20))
    print("reflection symmetry of the sixteen-supercharge part:", mirror(o, 5))
