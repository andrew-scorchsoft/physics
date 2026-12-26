"""Exact arithmetic for the left-right potential: explicit 2x2 matrices with fraction entries (real fields only,
which is all we need). Eq. (4) of arXiv:1907.07153v2. No shared code with lrmodel.py, so the two can check each other."""
from fractions import Fraction as Fr
def M(*rows): return [[Fr(x) for x in r] for r in rows]
def mul(*Ms):
    out = Ms[0]
    for B in Ms[1:]: out = [[sum(out[i][k]*B[k][j] for k in (0, 1)) for j in (0, 1)] for i in (0, 1)]
    return out
def T(A): return [[A[j][i] for j in (0, 1)] for i in (0, 1)]
def tr(*Ms): A = mul(*Ms); return A[0][0] + A[1][1]
def tilde(P): return [[P[1][1], -P[1][0]], [-P[0][1], P[0][0]]]          # sigma2 P* sigma2, P real
def V4(c, P, L, R):
    g = lambda n: Fr(str(c.get(n, 0))); Q = tilde(P); Pt, Lt, Rt = T(P), T(L), T(R)
    x, A, B, z, zl, zr = tr(Pt, P), tr(L, Lt), tr(R, Rt), tr(Q, Pt), tr(L, L), tr(R, R)
    v = g('l1')*x*x + 2*g('l2')*z*z + g('l3')*z*z + 2*g('l4')*x*z
    v += g('r1')*(A*A + B*B) + g('r2')*(zl*zl + zr*zr) + g('r3')*A*B + 2*g('r4')*zl*zr
    v += g('a1')*x*(A + B) + 2*g('a2')*z*(A + B) + g('a3')*(tr(P, Pt, L, Lt) + tr(Pt, P, R, Rt))
    v += 2*g('b1')*tr(P, R, Pt, Lt) + 2*g('b2')*tr(Q, R, Pt, Lt) + 2*g('b3')*tr(P, R, T(Q), Lt)
    return v
