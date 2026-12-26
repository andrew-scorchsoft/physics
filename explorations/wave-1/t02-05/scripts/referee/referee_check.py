"""Referee's checks for T02-05. Written from scratch: shares no code with the author's scripts.
Exact rational arithmetic unless a line says otherwise. Takes a few seconds."""
from fractions import Fraction as Q
from itertools import combinations
import random
random.seed(11); OK = []
def say(t, ok): OK.append(bool(ok)); print("PASS " if ok else "FAIL ", t)

# ---------- 1. Can a new vertex appear in Z1?  All three choices of which scalar is the gluon's partner.
# Scalars as index pairs. Z1 = [12 13 14 23 34 24]. The two supersymmetric (R) indices are {1,x}; the rest are flavour (F).
Z1 = [(1,2), (1,3), (1,4), (2,3), (3,4), (2,4)]
def arcs_partitions():
    for m in range(4, 7):
        for cut in combinations(range(6), m):
            yield [[(cut[i]+j) % 6 for j in range((cut[(i+1) % m]-cut[i]) % 6)] for i in range(m)]
def singlet_or_vector(arc, R):
    """an arc may end on ONE gluon-family leg: either a lone vector scalar, or matter forming an F singlet"""
    f = [i for l in arc for i in Z1[l] if i not in R]
    mat = [l for l in arc if len(set(Z1[l]) & set(R)) == 1]
    if not mat: return True
    fl = [i for l in mat for i in Z1[l] if i not in R]
    return len(mat) % 2 == 0 and all(fl.count(i) == len(mat)//2 for i in set(range(1, 5))-set(R))
res = {}
for x in (2, 3, 4):
    R = (1, x)
    res[x] = [a for a in arcs_partitions() if all(singlet_or_vector(b, R) for b in a)]
print("   gluon partner z^12:", res[2], "\n   gluon partner z^13:", res[3], "\n   gluon partner z^14:", res[4])
say("author's choice z^12, and z^13: no new vertex fits in Z1", not res[2] and not res[3])
say("choice z^14: exactly one 4-leg placement fits, so 'Z1 is untouched' is NOT true for that choice",
    len(res[4]) == 1 and sorted(map(sorted, res[4][0])) == [[0, 1], [2], [3], [4, 5]])
# In that placement legs 1,2 both carry R index 1 and legs 5,6 both carry R index 4: an R triplet, so the leg is the
# auxiliary field D (gauge field and scalar are R singlets). D couples without momenta, so the vertex sees only
# P12, p3, p4, P56. Three independent vectors cannot make a Levi-Civita term.
say("there each matter pair is an R triplet (leg = auxiliary D)",
    all(len({i for l in pr for i in Z1[l] if i in (1, 4)}) == 1 for pr in ([0, 1], [4, 5])))

# ---------- spinors over the rationals
def br(a, b): return a[0]*b[1]-a[1]*b[0]
class K:
    def __init__(s, A, B): s.A, s.B = A, B
    def a(s, i, j): return br(s.A[i], s.A[j])
    def b(s, i, j): return br(s.B[i], s.B[j])
    def s(s_, *I): return sum(s_.a(i, j)*s_.b(i, j) for i, j in combinations(I, 2))
def v(): return (Q(random.randint(-9, 9) or 5), Q(random.randint(-9, 9) or 7))
def kin(n, pa=(), pb=()):
    """pa: pairs with <ij>=0, pb: pairs with [ij]=0; momentum conservation solved on legs x,y"""
    while True:
        A = [v() for _ in range(n)]; B = [v() for _ in range(n)]
        for i, j in pa: c = Q(random.randint(2, 7)); A[j] = (c*A[i][0], c*A[i][1])
        for i, j in pb: c = Q(random.randint(2, 7)); B[j] = (c*B[i][0], c*B[i][1])
        lock = {l for p in pb for l in p}
        free = [l for l in range(n) if l not in lock]
        x, y = free[0], next((l for l in free[1:] if br(A[free[0]], A[l]) != 0), None)
        if y is None: continue
        d = br(A[x], A[y]); rest = [l for l in range(n) if l not in (x, y)]
        B[x] = tuple(-sum(br(A[l], A[y])*B[l][c] for l in rest)/d for c in (0, 1))
        B[y] = tuple(-sum(br(A[x], A[l])*B[l][c] for l in rest)/d for c in (0, 1))
        k = K(A, B)
        if all(k.s(*p) != 0 for p in ((0, 1), (0, 4), (0, 2)) if n == 6): return k

# ---------- 2. Double gluon pole (author's Prop. 2), by explicit sewing.
# A[phi1 q2 qb3 phib4 q5 qb6], poles s23, s56. <x|P_ij|y] style currents:
# on [23]=0 only the helicity whose 3-point factor is <2a><3a>/<23> survives, etc.
def residue(k, F, mode):
    """mode ('b','a'): [23]=0,<56>=0. Four-point factor [1a]^2<1b>^2 F(s1a,s1b) with |a],<b| read off the poles."""
    s1a, s1b = k.s(0, 1, 2), k.s(0, 4, 5)
    if mode == ('b', 'a'):  n = k.b(0,1)*k.a(1,2)*k.b(2,0) * k.a(0,4)*k.b(4,5)*k.a(5,0); return n*F(s1a, s1b)
    n = k.a(0,1)*k.b(1,2)*k.a(2,0) * k.b(0,4)*k.a(4,5)*k.b(5,0); return n*F(s1b, s1a)
sym = lambda s, u: 1/(s*u); asym = lambda s, u: s*s; symp = lambda s, u: s*s+u*u+3*s*u
def swap(k): return K(k.B, k.A)
def even(F):
    r = []
    for _ in range(6):
        k = kin(6, pa=[(4, 5)], pb=[(1, 2)])
        r.append(residue(k, F, ('b', 'a')) == residue(swap(k), F, ('a', 'b')))
    return all(r)
say("double pole: parity-even for symmetric F (two-derivative and polynomial)", even(sym) and even(symp))
say("double pole: parity-odd part appears for F = s^2, so banning it in ALL six-scalar amplitudes ties coefficients", not even(asym))
# also confirm N is not itself invariant, i.e. the two branches are different points
k = kin(6, pa=[(4, 5)], pb=[(1, 2)]); say("branches are genuinely different (s23=s56=0 on both)", k.s(1,2) == 0 == k.s(4,5) and k.a(1,2) != 0 != k.b(4,5))

# ---------- 3. Author's Prop. 3 closed form, tested on the GLUON component (author tested the scalar one).
# legs +,+,- | -,-,+ : product of two contact four-gluon amplitudes on s_T=0 against the closed form.
allok = True
for _ in range(8):
    while True:      # kinematics with s123=0, built from P123 = |r>[t|
        A = [v() for _ in range(6)]; B = [v() for _ in range(6)]
        r, t = v(), v(); d = br(A[0], A[1])
        if d == 0 or br(A[3], A[4]) == 0: continue
        T = [[r[a]*t[c]-A[2][a]*B[2][c] for c in (0,1)] for a in (0,1)]
        B[0] = tuple((T[0][c]*A[1][1]-T[1][c]*A[1][0])/d for c in (0,1)); B[1] = tuple((A[0][0]*T[1][c]-A[0][1]*T[0][c])/d for c in (0,1))
        d = br(A[3], A[4]); T = [[-r[a]*t[c]-A[5][a]*B[5][c] for c in (0,1)] for a in (0,1)]
        B[3] = tuple((T[0][c]*A[4][1]-T[1][c]*A[4][0])/d for c in (0,1)); B[4] = tuple((A[3][0]*T[1][c]-A[3][1]*T[0][c])/d for c in (0,1))
        break
    k = K(A, B); assert k.s(0,1,2) == 0
    assert all(sum(A[i][a]*B[i][c] for i in range(6)) == 0 for a in (0,1) for c in (0,1))
    # helicities 1+ 2+ 3- 4- 5- 6+
    left = k.b(0,1)**2 * br(A[2], r)**2; right = k.a(3,4)**2 * br(B[5], t)**2
    sand = sum(k.a(2, l)*k.b(l, 5) for l in range(3))
    closed = (k.b(0,1)*k.a(3,4)*sand)**2
    allok &= left*right == closed
say("a00^2 pole: closed form has the right all-gluon residue too", allok)

# ---------- 4. Counting at order k=2, with and without reflection symmetry.
mon = [(2,0), (1,1), (0,2)]
adj = 3; alt_all = 3; alt_sym = len({tuple(sorted(m)) for m in mon})
say("order k=2: 3+2 = 5 with reflection symmetry, 3+3 = 6 without; only 2 if every six-scalar amplitude must be even",
    (adj+alt_sym, adj+alt_all, alt_sym) == (5, 6, 2))

# ---------- 5. A second rival with FINITE spin at each level: a weighted average of two open strings.
# Sung's four-point conditions (2609.29919 sec 2.4) are linear, so averages keep them. Coefficients with g=1, in units of zeta values:
# a00 = z2 <x^2>, a20 = z4 <x^4>, a21 = (z4/4) <x^4>, x = alpha'. z4 = (2/5) z2^2.
def avg(w, x1, x2, p): return w*x1**p+(1-w)*x2**p
w, x1, x2 = Q(1, 2), Q(1), Q(1, 2)
r20 = Q(2,5)*avg(w,x1,x2,4)/avg(w,x1,x2,2)**2
print("   average of strings with alpha' = 1 and 1/2:  a20/a00^2 =", r20, "(string: 2/5)")
say("average of two strings breaks the sixteen-supercharge relation", r20 != Q(2, 5))
def legendre(n, x):
    a, b = Q(1), x
    if n == 0: return a
    for m in range(1, n): a, b = b, ((2*m+1)*x*b-m*a)/(m+1)
    return b
def coeffs(poly_vals, deg):
    """Legendre coefficients of a polynomial given as a function, by exact linear solve"""
    pts = [Q(2*i-deg, deg+1) for i in range(deg+1)]
    M = [[legendre(l, x) for l in range(deg+1)]+[poly_vals(x)] for x in pts]
    n = deg+1
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
        M[c] = [y/M[c][c] for y in M[c]]
        for r in range(n):
            if r != c: M[r] = [y-M[r][c]*z for y, z in zip(M[r], M[c])]
    return [M[i][-1] for i in range(n)]
def Rn(n):                      # residue of Veneziano F at s=n (alpha'=1): (1/n!) prod_{j=1}^{n-1}(u+j), u=n(x-1)/2
    def f(x):
        u = Q(n)*(x-1)/2; r = Q(1)
        for j in range(1, n): r *= u+j
        for j in range(1, n+1): r /= j
        return r
    return f
say("each string's residues have non-negative Legendre coefficients, levels 1-8 (so do averages)",
    all(min(coeffs(Rn(n), n-1)) >= 0 for n in range(1, 9)))

# ---------- 6. Infinite-spin tower: residue 2/(3-x), Legendre coefficients (2l+1) Q_l(3) > 0.  Series, exact lower bounds.
def pos(l, terms=60):   # int x^m P_l >= 0 for all m, so any partial sum of 1/(3-x)=sum x^m/3^(m+1) is a lower bound
    c = [Q(0)]*(l+1); a, b = [Q(1)], [Q(0), Q(1)]
    P = a if l == 0 else b
    for m in range(1, l):
        new = [Q(0)]*(m+2)
        for i, y in enumerate(b): new[i+1] += (2*m+1)*y/(m+1)
        for i, y in enumerate(a): new[i] -= m*y/(m+1)
        a, b = b, new; P = b
    tot = Q(0)
    for m in range(terms):
        tot += sum(y*Q(2, i+m+1) for i, y in enumerate(P) if (i+m) % 2 == 0)/Q(3)**(m+1)
    return tot > 0
say("infinite-spin tower: Legendre coefficients positive, l = 0..10", all(pos(l) for l in range(11)))
print("ALL PASS" if all(OK) else "SOMETHING FAILED"); raise SystemExit(0 if all(OK) else 1)
