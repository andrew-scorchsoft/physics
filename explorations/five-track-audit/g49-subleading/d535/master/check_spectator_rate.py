"""Singlet charge rate of a charged spectator string z.

z charged under our U(1) (string from our D(-1) to another brane, coincident).  Every closed bilinear cochain at weight six
     has singlet part of [z* c z N] = g1, with g1 the same number that appears in X, A, Abar.
Uses D502's own bilinear spectator complex.  F inert.
"""
import os, sys, io, contextlib
os.environ["BVP"] = str(2**61 - 1)
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "..", "..", "d502"))
src = open(os.path.join(here, "..", "..", "d502", "check_spectator.py")).read()
cut = src.index("def sp_space"); head = src[:src.index("\n", cut) + 1]
sys.argv = sys.argv[:1]
ns = {"__name__": "spect"}; exec(compile(head, "check_spectator_head", "exec"), ns)
globals().update({k: v for k, v in ns.items() if not k.startswith("__")})
from fractions import Fraction
def mono(*a):
    x = one
    for n in a: x = mul(x, var(n))
    (k, c), = x.items(); return k, c
def rr(v):
    a, b, x, y = P, v % P, 0, 1
    while b > 10**6: q = a // b; a, b, x, y = b, a - q * b, y, x - q * y
    return Fraction(b, y)
def row(x, *a):
    k, c = mono(*a); return rr(x.get(k, 0) * inv(c))
N01 = (('w', 0), ('wb', 1)); N10 = (('w', 1), ('wb', 0))
def singlet(x):
    """coefficient r in z*_a c z_a (w0 wb1 - w1 wb0) r, separated from the triplet z* sigma z . w sigma wb (traceless in z)"""
    zs, c = ('*', 'z', 0), ('c',)
    a = row(x, zs, c, ('z', 0), *N01); b = row(x, zs, c, ('z', 0), *N10); return (a - b) / 2
def lab(x):
    return " ".join(map(str, names(next(iter(x)))))
Kc = sp_contents(12, -1); Ks = [x for c_ in Kc for x in invariants(c_)]
print(len(Ks), "charged-spectator generators bilinear in z")
mv = [(lab(x), singlet(dd(x))) for x in Ks if singlet(dd(x))]
print("   those moving the singlet rate [z* c z N]:", mv)
# the one generator without z that feeds the z sector is c* c N, through dS/dc ~ z* z
u = add_(mul(var(('w', 0)), var(('wb', 1))), mul(var(('w', 1)), var(('wb', 0))), -1); K1 = mul(mul(var(('*', 'c')), var(('c',))), u)
g1row = singlet(br(Sp, K1, fu)); Xrow = row(br(S0, K1, fu), ('*', 'w', 0), ('c',), ('w', 0), ('w', 0), ('wb', 1))
print("   u1 = c* c N gives [z* c z N] =", g1row, " and [w* c w0^2 wb1] =", Xrow); assert g1row == Xrow == 1
other = []
for x in space(12, -1)[0]:
    if any(base(n) in prim for n in names(next(iter(x)))): continue
    v = singlet(br(Sp, x, fu))
    if v: other.append((lab(x), v))
print("   z-free generators feeding it:", other); assert len(other) == 1
print("PASS")
