"""(a) One holomorphic and one antiholomorphic limit on tree amplitudes.
   (b) The one-loop obstruction from the four-graviton all-plus amplitude."""
from fractions import Fraction as F
from trees import *
from double_residue import data, amp, add, zstar, EPS, DEL

print("(a) lambda~_i = w_i (1, zb_i); 1+ 2+ 3- | - - +")
z, _ = data(6); w = [F(3), F(5), F(-7), F(2)]; zb = [F(1, 3), F(4, 5), F(-2, 7), F(11, 3)]
h = (1, 1, -1, -1, -1, 1)
def A(z1, zb2):
    b = [zb[0], zb2, zb[2], zb[3]]
    return amp([z1]+z[1:], [(x, x*y) for x, y in zip(w, b)], h)
e, d = EPS, DEL
A0 = A(z[1]+F(1, 7), zb[2]+F(1, 5))
shift = zb[2] + w[0]*(zb[2]-zb[0])/w[1]       # where zb_P = zb_3 for P = 1+2
print("  z1->z2 first, zb2->zb3 second      :", float(e*d*A(z[1]+e, zb[2]+d)/A0))
print("  zb2->zb3 first, z1->z2 second      :", float(e*d*A(z[1]+d, zb[2]+e)/A0))
print("  z1->z2 first, then zb_(12)->zb3    :", float(e*d*A(z[1]+e, shift+d)/A0))
z23 = (w[1]*z[1]+w[2]*z[2])/(w[1]+w[2])        # z of P = 2+3 when zb2 = zb3
print("  zb2->zb3 first, then z1->z_(23)    :", float(e*d*A(z23+d, zb[2]+e)/A0))

print("(b) one-loop A4(1+2+3+4+) = ([12][34]/<12><34>)^2 (s^2+t^2+u^2), constant dropped")
def A4loop(z1, z2, z3, lt):
    """On s123=0 leg I is massless: lam_I lt_I = -(p1+p2+p3)."""
    z_ = (z1, z2, z3); lam = [(F(1), x) for x in z_]
    P = [sum(c) for c in zip(*[outer(lam[i], lt[i]) for i in range(3)])]
    assert P[0]*P[3] - P[1]*P[2] == 0
    lI, tI = (F(1), P[2]/P[0]), (-P[0], -P[1])
    s, t, u = (ang(lam[a], lam[b])*sq(lt[a], lt[b]) for a, b in ((0,1),(1,2),(0,2)))
    assert s+t+u == 0
    T = sq(lt[0], lt[1])*sq(lt[2], tI)/(ang(lam[0], lam[1])*ang(lam[2], lI))
    return T**2*(s*s+t*t+u*u)
z, lt = data(6); L = lt[:3]; z3 = z[2]
c = []
for x in (F(1), F(1, 3), F(1, 1000)):
    c.append(x**2*A4loop(zstar(z3+x, z3, L), z3+x, z3, L))
print("  z23^2 * A4 on s123=0 is independent of z23:", c[0] == c[1] == c[2], " value nonzero:", c[0] != 0)
a, b = sq(L[0], L[1]), sq(L[0], L[2])
Atree = amp(z[2:], [add(*L)]+lt[3:], (-1, -1, 1, 1))
print("  tree A4(I- 4- 5+ 6+) at z_I=z3 nonzero:", Atree != 0)
print("  => first-moment obstruction Res_{z2->z3} z23 Res_{z1->z*} of the 6-graviton 1+2+3+4-5+6+ amplitude:",
      "nonzero" if -c[0]*Atree/(a+b) != 0 else "zero")

print("(c) angle weight W_a = L+1 - (sum of helicities)/2 for four gravitons at L loops")
for Lp in range(4):
    print("  L=%d:" % Lp, {k: Lp+1-(2*k-(4-k)*2)//2 for k in (4, 3, 2)}, "(key = number of plus helicities)")
