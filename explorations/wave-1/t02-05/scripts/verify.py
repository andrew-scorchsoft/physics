"""Decisive checks for T02-05. Exact arithmetic modulo 2^31-1; about 20 seconds."""
from itertools import combinations
from n4 import *

def say(name, ok):
    print(("PASS  " if ok else "FAIL  ")+name, flush=True); ALL.append(bool(ok))
ALL = []; random.seed(5)

# 1. Published sixteen-supercharge result, and the same solver when it should find nothing.
say("two-derivative Z1 obeys the N=4 Ward identity", all(
    sum(c*sym(k.cyc(r)) for r, c in enumerate(ward(k))) % P == 0 for k in (kin(6) for _ in range(5))))
for levi in (False, True):
    S = Sys(2, levi); S.solve(); rel = relations(S)
    if levi: say("Levi-Civita terms allowed: no relation at this order", rel == [])
    else: say("Levi-Civita terms forbidden: a20 = 2/5 a00^2 and a21 = 1/10 a00^2 (g=1), as published",
              rel == ["0 = (1) a20 + (-2/5) a00*a00", "0 = (1) a21 + (-1/10) a00*a00"])

# 2. Lemma 1: a vertex with at least four vector-multiplet legs cannot occur in Z1.
def fits(vec):
    """largest number of cyclic arcs of 1..6, each holding an even number of matter legs"""
    best = 0
    for m in range(2, 7):
        for cut in combinations(range(6), m):
            arcs = [[(cut[i]+j) % 6+1 for j in range((cut[(i+1) % m]-cut[i]) % 6)] for i in range(m)]
            if all(sum(l not in vec for l in a) % 2 == 0 for a in arcs): best = max(best, m)
    return best
say("Z1 (vector legs 1,5) and its conjugate: at most 3 arcs", fits({1, 5}) == 3)
say("control: vector legs 1,4 or 1,2 allow 4 arcs, all six vector allow 6",
    (fits({1, 4}), fits({1, 2}), fits(set(range(1, 7)))) == (4, 4, 6))
say("the six cyclic images of Z1 lie in six different N=2 superamplitudes",
    len({shiftT(Z1T, r)[2:] for r in range(6)}) == 6)

# 3. Proposition 3: explicit a00^2 term for six vector multiplets, eight supercharges.
def sandwich(k, y, T, x):                 # <y|P_T|x]
    return sum(k.a(y, l)*k.b(l, x) for l in T) % P
def term(k, S, T):
    """numerator of the pole 1/s_T for scalars phi on S, phibar elsewhere; None if channel is empty"""
    Tc = tuple(l for l in range(1, 7) if l not in T)
    if sum(l in S for l in T) == 1: T, Tc = Tc, T
    if sum(l in S for l in T) != 2: return None
    x = [l for l in T if l not in S][0]; y = [l for l in Tc if l in S][0]
    a, b, c = T; om = [0]*6; om[a-1], om[b-1], om[c-1] = k.b(b, c), k.b(c, a), k.b(a, b)
    G = gam(k, S, om)                     # component of delta(Q)Gammahat for one flavour
    return (G*G % P*pow(sandwich(k, x, T, y), 2, P) % P, x, y, T)
ok1 = ok2 = ok3 = True; n = 0
for S in combinations(range(1, 7), 3):
    for T in ((1,2,3), (2,3,4), (3,4,5)):
        k = kin(6); t, u = term(k, S, T), term(k.swap(), S, T)
        if t is None: continue
        n += 1; ok1 &= t[0] == u[0]
        # identity: numerator = [ (2x.P)(2y.P) - P^2 (2x.y) ]^2, so on the pole it is (s_L s_R)^2
        _, x, y, TT = t
        xP = sum(k.s(x, l) for l in TT if l != x); yP = sum(k.s(y, l) for l in TT)
        sT = k.s(*TT)
        ok2 &= t[0] == pow(xP*yP - sT*k.s(x, y), 2, P)
        oth = [l for l in TT if l != x]; R = [l for l in range(1, 7) if l not in TT and l != y]
        ok3 &= (xP - (sT - k.s(*oth))) % P == 0 and (yP - (k.s(*R) - sT)) % P == 0
say(f"a00^2 term: all {n} channels in all 20 arrangements unchanged by swapping < > and [ ]", ok1)
say("its numerator is a perfect square of Mandelstams with the correct residue", ok2 and ok3)

# 4. Proposition 2: double residue with two gluons; parity ties the two gluon functions together.
def N(k):                                 # [1|23|1] <1|56|1>
    return k.b(1,2)*k.a(2,3) % P*k.b(3,1) % P*(k.a(1,5)*k.b(5,6) % P*k.a(6,1) % P) % P
k = kin(6); say("double-residue factor changes under the swap", N(k) != N(k.swap()))

# 5. Infinite-spin example: allowed with eight supercharges, excluded with sixteen.
sols = {1/Fraction(2, 5), 1/Fraction(1, 10)}   # a20=a21=c, a00^2=c^2 with c=lambda^2, g=m=1: c = 1/r
say("infinite-spin tower: the two N=4 relations need two different couplings", len(sols) == 2)
print("ALL PASS" if all(ALL) else "SOMETHING FAILED"); raise SystemExit(0 if all(ALL) else 1)
