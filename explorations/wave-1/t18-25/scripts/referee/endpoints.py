"""Referee's second script, exact arithmetic throughout (only the search loops choose which point to test).

A. Alternative left-right model: what an earlier 'both ends' test (2109.01671 with k=1, 2211.08445 App. B)
   already catches, and what only the author's closed-form interior test catches.
B. Counterexample to the author's follow-up idea that the lowest direction of the left-right potential
   always has one triplet off, or two triplets of equal size and shape.
Run: python endpoints.py   (a few seconds)"""
from fractions import Fraction as F
from independent import V_alrm, V_lr, M, sgn, list_alrm, rule_alrm, list_lr_l2l4zero

def far_end(c):      # exact sign of h(0) = m + sqrt((l1+l2) G)
    l1, l2, r1, r2, a1, a2, a3 = c
    return sgn(a1+(a2+a3)/2, (l1+l2)*min(r1, (r1+r2)/2))
def part_a():
    printed = tuple(map(F, ("1", "-4/5", "1", "1", "-7/10", "0", "0")))
    assert list_alrm(printed) and not rule_alrm(printed)
    print("A1. one-angle example with a2=a3=0: far-end sign", far_end(printed), "(negative: the older end test catches it)")
    c = tuple(map(F, ("1", "-4/5", "1", "2", "-11/25", "1/5", "-1/5")))
    assert list_alrm(c) and far_end(c) > 0 and not rule_alrm(c)
    Z = M([[0], [0]])
    best = min((V_alrm(c, M([[F(p, 100), 0], [0, 1]]), M([[F(t, 100)], [0]]), Z), str(F(p, 100)), str(F(t, 100)))
               for p in range(80, 96) for t in range(80, 100))
    assert best[0] < 0
    print("A2.", list(map(str, c)), "passes the published list and both ends; V4 =", *best)

def part_b():
    # l1..l4, r1..r4, a1, a3
    c = tuple(map(F, ("34/5", "0", "0", "0", "1", "-19/20", "1/4", "0", "-7/2", "5")))
    l1, _, _, _, r1, r2, r3, _, a1, a3 = c
    # special families, worst bidoublet angle u=1 (the potential falls as u rises, for every triplet shape s>=0).
    # stable iff 4 l1 Q(s) - (m - D s)^2 > 0 on [0,1]; both are quadratics in s with negative discriminant.
    m, D = a1+a3/2, a3/2
    for name, q0, q2 in (("one triplet", r1+r2, -r2), ("equal pair", (2*(r1+r2)+r3)/4, -r2/2)):
        A, B, C = 4*l1*q2-D*D, 2*m*D, 4*l1*q0-m*m
        print(f"B.  {name}: {A} s^2 + {B} s + {C}, discriminant {B*B-4*A*C}")
        assert A > 0 and C > 0 and B*B-4*A*C < 0
    P = M([[0, 0], [0, 1]]); T = lambda p, q: M([[0, p], [q, 0]])
    from itertools import product
    best = None
    for swap, x, p, q in product((0, 1, 2, 3), range(80, 92, 2), range(208, 228, 2), range(176, 194, 2)):
        x, p, q = F(x, 100), F(p, 100), F(q, 100)
        L = T(x, 0) if swap % 2 else T(0, x)
        R = T(p, q) if swap < 2 else T(q, p)
        v = V_lr(c, P, L, R)
        if best is None or v < best[0]: best = (v, swap, x, p, q)
    v, swap, x, p, q = best
    L = f"[[0,{x}],[0,0]]" if swap % 2 else f"[[0,0],[{x},0]]"
    R = f"[[0,{p}],[{q},0]]" if swap < 2 else f"[[0,{q}],[{p},0]]"
    print("B.  unequal triplets: V4 =", v, "=", float(v), "at Phi=diag(0,1), Delta_L =", L, "Delta_R =", R)
    assert v < 0
    # formula check of the reduction used for the two families
    for s_p, s_q in ((F(3, 5), F(1, 5)), (F(1, 5), F(3, 5))):
        N = s_p**2+s_q**2; s = abs(s_p**2-s_q**2)/N; Z = T(0, 0)
        lo = min(V_lr(c, P, T(s_p, s_q), Z), V_lr(c, P, T(s_q, s_p), Z))
        assert lo == l1+(m-D*s)*N+(r1+r2*(1-s*s))*N*N
        lo = min(V_lr(c, P, T(s_p, s_q), T(s_p, s_q)), V_lr(c, P, T(s_q, s_p), T(s_q, s_p)), V_lr(c, P, T(s_p, s_q), T(s_q, s_p)), V_lr(c, P, T(s_q, s_p), T(s_p, s_q)))
        assert lo == l1+(m-D*s)*2*N+(2*(r1+r2*(1-s*s))+r3)*N*N
    print("B.  does the published left-right list accept this point?", list_lr_l2l4zero(c))
if __name__ == "__main__":
    part_a(); part_b()
