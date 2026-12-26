"""Referee's own check of T18-25, written before reading PROOF.md or the author's scripts.

Every list was typed in from the arXiv sources. Each example is a rational coupling point plus
explicit rational (or Gaussian rational) fields, and V4 is evaluated from the matrices as printed.
Square roots in the lists are compared by a sign-exact routine, so nothing rests on floats.
Run: python independent.py   (about 20 seconds)
"""
from fractions import Fraction as F
import random, math
import numpy as np

def sgn(p, q):
    """exact sign of p + sqrt(q), q >= 0 rational"""
    assert q >= 0
    if p >= 0: return 1 if (p > 0 or q > 0) else 0
    return (q > p*p) - (q < p*p)

# Gaussian rationals as (re, im) pairs
class G:
    def __init__(s, a=0, b=0): s.a, s.b = F(a), F(b)
    def __add__(s, o): o = o if isinstance(o, G) else G(o); return G(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __mul__(s, o): o = o if isinstance(o, G) else G(o); return G(s.a*o.a-s.b*o.b, s.a*o.b+s.b*o.a)
    __rmul__ = __mul__
    def c(s): return G(s.a, -s.b)
def mm(*Ms):
    A = Ms[0]
    for B in Ms[1:]:
        A = [[sum((A[i][k]*B[k][j] for k in range(len(B))), G()) for j in range(len(B[0]))] for i in range(len(A))]
    return A
def dag(A): return [[A[i][j].c() for i in range(len(A))] for j in range(len(A[0]))]
def conj(A): return [[x.c() for x in r] for r in A]
def tr(A): return sum((A[i][i] for i in range(len(A))), G())
s2 = [[G(), G(0, -1)], [G(0, 1), G()]]
def tilde(P): return mm(s2, conj(P), s2)
def M(rows): return [[x if isinstance(x, G) else G(x) for x in r] for r in rows]
def real(x):
    assert x.b == 0; return x.a

# ---------- 1. ALRM, 2111.08582 eq. V4alpha -------------------------------------------------
def V_alrm(c, P, L, R):
    l1, l2, r1, r2, a1, a2, a3 = c; Pt = tilde(P)
    S = tr(mm(dag(P), P)); X = tr(mm(dag(L), L)); Y = tr(mm(dag(R), R))
    v = l1*(S*S) + l2*(tr(mm(dag(Pt), P))*tr(mm(dag(P), Pt))) + r1*(X*X+Y*Y) + 2*r2*(X*Y) + 2*a1*(S*(X+Y))
    v = v + 2*a2*(tr(mm(dag(L), P, dag(P), L)) + tr(mm(dag(R), dag(P), P, R)))
    v = v + 2*a3*(tr(mm(dag(L), Pt, dag(Pt), L)) + tr(mm(dag(R), dag(Pt), Pt, R)))
    return real(v)
def list_alrm(c):
    l1, l2, r1, r2, a1, a2, a3 = c
    return (l1 > 0 and l1+l2 > 0 and r1 > 0 and r1+r2 > 0 and
            all(sgn(a1+a, l1*g) > 0 for a in (a2, a3) for g in (r1, (r1+r2)/2)))
def rule_alrm(c):   # my own derivation: minimise m - d u + sqrt(G(l1+l2(1-u^2))) over u in [0,1]
    l1, l2, r1, r2, a1, a2, a3 = c
    if not (l1 > 0 and l1+l2 > 0 and r1 > 0 and r1+r2 > 0): return False
    g = min(r1, (r1+r2)/2); m = a1+(a2+a3)/2; d = abs(a2-a3)/2
    if sgn(m-d, l1*g) <= 0: return False
    if l2 < 0 and d*d*l1 < g*l2*l2 and sgn(m, (l1+l2)*(g+d*d/l2)) <= 0: return False
    return True
def check_alrm():
    # satisfies also the extra demands of 2605.20794: l2<=0, l1+2 l2>=0, r2>=r1>=0, a2>=a3
    c = tuple(map(F, ("1", "-1/2", "1", "2", "-37/50", "1/5", "-1/5")))
    l1, l2, r1, r2, a1, a2, a3 = c
    assert list_alrm(c) and l1+2*l2 >= 0 and r2 >= r1 and a2 >= a3 and not rule_alrm(c)
    # fields: Phi = diag(p,q), chi_R=0, chi_L on the lighter Phi Phi^dag direction for a2>a3 => small eta
    best = min((V_alrm(c, M([[F(p, 20), 0], [0, 1]]), M([[F(t, 20)], [0]]), M([[0], [0]])), p, t)
               for p in range(0, 21) for t in range(0, 41))
    assert best[0] < 0
    print("ALRM: list accepts", list(map(str, c)), "V4 =", best[0], "at p,t =", best[1:], "(also passes 2605.20794's list)")

def gen_orbit_min_alrm(c, n=400):
    """independent of the closed rule: grid over u and the exact 2x2 copositive margin"""
    l1, l2, r1, r2, a1, a2, a3 = map(float, c)
    if min(l1, l1+l2, r1, r1+r2) <= 0: return -1
    u = np.linspace(0, 1, n+1); g = np.linspace(0, 1, 41)    # g = share of X
    q = r1*(g**2+(1-g)**2)+2*r2*g*(1-g)
    e = np.minimum(a2*(1+u)/2+a3*(1-u)/2, a2*(1-u)/2+a3*(1+u)/2)
    return np.min(a1+e[:, None]+np.sqrt((l1+l2*(1-u*u))[:, None]*q[None, :]))
def random_alrm(N=6000):
    rng = random.Random(7); bad = near = listbad = acc = 0
    for _ in range(N):
        c = tuple(F(rng.randint(lo, hi), 50) for lo, hi in ((1, 100), (-100, 100), (1, 100), (-100, 100), (-100, 50), (-100, 100), (-100, 100)))
        m = gen_orbit_min_alrm(c)
        if abs(m) < 2e-4: near += 1; continue
        if (m > 0) != rule_alrm(c): bad += 1
        if list_alrm(c):
            acc += 1; listbad += (m < 0)
    print(f"ALRM random: {N} points, {near} too close to call, corrected rule wrong {bad}, list accepts {acc} of which unstable {listbad}")
    assert bad == 0
# random full-field descent, to test the orbit-space reduction itself
def field_test_alrm(n=40):
    rng = np.random.default_rng(3); worst = 0
    for _ in range(n):
        c = [rng.uniform(.1, 2), 0, rng.uniform(.1, 2), 0, *rng.uniform(-1.5, 1, 3)]
        c[1] = rng.uniform(-c[0], 1); c[3] = rng.uniform(-c[2], 2)
        l1, l2, r1, r2, a1, a2, a3 = c
        f = 1e9
        s = np.array([[0, -1j], [1j, 0]])
        for _ in range(4000):
            P = rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)); L = rng.normal(size=2)+1j*rng.normal(size=2); R = rng.normal(size=2)+1j*rng.normal(size=2)
            P /= np.sqrt(np.trace(P.conj().T@P).real); X = 1.; 
            w = rng.uniform(); L *= np.sqrt(w)/np.linalg.norm(L); R *= np.sqrt(1-w)/np.linalg.norm(R)
            Pt = s@P.conj()@s
            f0 = l1+l2*abs(np.trace(Pt.conj().T@P))**2; g0 = r1*(w*w+(1-w)**2)+2*r2*w*(1-w)
            h = 2*a1+2*a2*(np.linalg.norm(P.conj().T@L)**2+np.linalg.norm(P@R)**2)+2*a3*(np.linalg.norm(Pt.conj().T@L)**2+np.linalg.norm(Pt@R)**2)
            f = min(f, h/2+math.sqrt(max(f0*g0, 0)))
        worst = min(worst, f-gen_orbit_min_alrm(c))
    print("ALRM: lowest (random fields - orbit formula) =", round(worst, 6), "(must not be below about -1e-3)")
    assert worst > -1e-3

# ---------- 2. left-right with triplets, 1907.07153 ------------------------------------------
def V_lr(c, P, DL, DR):
    l1, l2, l3, l4, r1, r2, r3, r4, a1, a3 = c; Pt = tilde(P)
    S = tr(mm(dag(P), P)); z = tr(mm(Pt, dag(P))); zb = tr(mm(dag(Pt), P))
    X = tr(mm(DL, dag(DL))); Y = tr(mm(DR, dag(DR)))
    xl = tr(mm(DL, DL)); yl = tr(mm(DR, DR)); xb = tr(mm(dag(DL), dag(DL))); yb = tr(mm(dag(DR), dag(DR)))
    v = l1*(S*S)+l2*(z*z+zb*zb)+l3*(z*zb)+l4*(S*(z+zb))+r1*(X*X+Y*Y)+r2*(xl*xb+yl*yb)+r3*(X*Y)+r4*(xl*yb+xb*yl)
    v = v+a1*(S*(X+Y))+a3*(tr(mm(P, dag(P), DL, dag(DL)))+tr(mm(dag(P), P, DR, dag(DR))))
    return real(v)
def list_lr_l2l4zero(c):
    """boxed list at l2=l4=0, with both the literal '=>' conditions kept. l2=0 makes f4 undefined, but
    its guard |4 l2|>|l4| is false; every other line is imposed."""
    l1, l2, l3, l4, r1, r2, r3, r4, a1, a3 = c; assert l2 == 0 == l4
    f = [l1, l1+l3] + ([l1] if l3 > 0 else [])
    g = [r1, r1+r2, (r3+2*r1)/4, (r3-2*abs(r4)+2*(r1+r2))/4]
    if min(f+g) <= 0: return False
    gm = min(g)
    con = [(a1, 4*l1*r1), (a1+a3, 4*l1*r1), (a1+a3/2, 4*l1*(r1+r2)), (a1, 4*l1*g[2]), (a1+a3, 4*l1*g[2]),
           (a1+a3/2, 4*l1*g[3]), (a1+a3/2, 4*(l1+l3)*gm)]
    return all(sgn(p, q) > 0 for p, q in con)
def check_lr():
    c = tuple(map(F, ("1", "0", "-4/5", "0", "1", "1", "4", "0", "-12/25", "-4/5")))
    assert list_lr_l2l4zero(c)
    Z = M([[0, 0], [0, 0]])
    best = min((V_lr(c, M([[a, 0], [0, b]]), Z, M([[0, F(t, 100)], [0, 0]])), str(a), str(b), F(t, 100))
               for a, b in ((F(q, 100), 1) for q in range(84, 95)) for t in range(86, 96))
    best = min(best, min((V_lr(c, M([[a, 0], [0, b]]), Z, M([[0, F(t, 100)], [0, 0]])), str(a), str(b), F(t, 100))
               for a, b in ((1, F(q, 100)) for q in range(84, 95)) for t in range(86, 96)))
    print("LR triplet: list accepts", list(map(str, c)), "V4 =", best[0], "Phi=diag, Delta_R=t e12:", *best[1:])
    assert best[0] < 0

# ---------- 3. 2HDM, 2203.11462 Theorem 1 ----------------------------------------------------
def sym_ok_2hdm(L):
    """Theorem 1(2) at L1=L2=1, so all roots are of rationals"""
    L1, L2, L3, L4, L5, L6, L7 = L; assert L1 == L2 == 1
    s = L3+L4+L5
    D = 4*(12-12*L6*L7+s*s)**3-(72*s+36*L6*L7*s-2*s**3-108*L7**2-108*L6**2)**2
    if not (D >= 0 and L3+2 >= 0 and L3+L4-L5+2 >= 0 and s+2 >= 0 and (L6-L7)**2 <= 4*(s+2)): return False, D
    return (s <= 6 or (L6+L7)**2 <= 4*(s-2)), D
def V_2hdm(L, a, b):
    L1, L2, L3, L4, L5, L6, L7 = L
    ip = sum((x.c()*y for x, y in zip(a, b)), G()); A = sum((x.c()*x for x in a), G()).a; B = sum((x.c()*x for x in b), G()).a
    re2 = 2*(ip*ip).a
    return L1*A*A+L2*B*B+L3*A*B+L4*(ip*ip.c()).a+L5/2*re2+(L6*A+L7*B)*2*ip.a
def check_2hdm():
    L = tuple(map(F, (1, 1, "-1", "31/10", "4", "1", "1")))   # real direction positive, complex relative phase not
    ok, D = sym_ok_2hdm(L); assert ok and D > 0
    # relative phase cos = -1/4 is the minimum; use the rational point on the circle nearby
    best = min((V_2hdm(L, [G(1), G(0)], [G(F(-(2*t*s), t*t+s*s), F(t*t-s*s, t*t+s*s)), G(0)]), t, s) for s in range(1, 12) for t in range(1, 40))
    print("2HDM: Theorem 1(2) accepts", list(map(str, L)), "Delta =", D, " V4 =", best[0]); assert best[0] < 0

# ---------- 4. compact 341 -------------------------------------------------------------------
def V_341(l, e, r, c):
    ip = lambda a, b: sum(x*y for x, y in zip(a, b))
    return (l[0]*ip(e, e)**2+l[1]*ip(r, r)**2+l[2]*ip(c, c)**2+l[3]*ip(e, e)*ip(r, r)+l[4]*ip(e, e)*ip(c, c)+l[5]*ip(r, r)*ip(c, c)
            + l[6]*ip(e, r)**2+l[7]*ip(e, c)**2+l[8]*ip(r, c)**2)
def list_341_short(l):
    return min(l[:3]) > 0 and sgn(l[3], 4*l[0]*l[1]) > 0 and sgn(l[3]+l[6], 4*l[0]*l[1]) > 0
def check_341():
    l = [F(1)]*3+[F(0), F(-3), F(0)]+[F(1)]*3         # l7,l8,l9 > 0, so all charged masses^2 are positive too
    e, r, c = (1, 0, 0, 0), (0, 0, 0, 0), (0, 1, 0, 0)
    assert list_341_short(l) and V_341(l, e, r, c) < 0
    print("341 short list: accepts l5 = -3 with l7=l8=l9=1; V4 =", V_341(l, e, r, c), "(the list never mentions l5, l6, l8, l9)")
    l2 = [F(1)]*3+[F(0), F(1), F(1), F(0), F(-4), F(0)]
    print("341 long list, literal case split (l5,l6>0 => only the short list): l8=-4 gives V4 =", V_341(l2, e, r, (1, 0, 0, 0)))
    assert list_341_short(l2) and V_341(l2, e, r, (1, 0, 0, 0)) < 0

# ---------- 5. scotogenic + singlet, 2606.26752 eq. bfb ---------------------------------------
def list_scot(l):
    """l1=l2=l6=4 so roots are rational"""
    l1, l2, l3, l4, l5, l6, l7, l8 = l; assert l1 == l2 == l6 == 4
    la = F(3, 4)*l6+l3+l7+l8
    return (l8+2 > 0 and l7+2 > 0 and l3+2 > 0 and l3+l4+2 > abs(l5)/2 and la+l4 > abs(l5)/2)
def check_scot():
    l = tuple(map(F, (4, 4, "-6/5", 2, "1/10", 4, "-6/5", "-6/5"))); l1, l2, l3, l4, l5, l6, l7, l8 = l
    assert list_scot(l)
    # H=(1,0), eta=(0,1), S=1 : H^dag eta = 0
    v = (l1+l2+l6)/4+l3+l7+l8
    print("scotogenic: list accepts", list(map(str, l)), " V4(H=(1,0),eta=(0,1),S=1) =", v); assert v < 0

# ---------- 6. two singlets + doublet, 2011.11262 --------------------------------------------
def check_singlets():
    # V = h^4 + h^2(x^2 - y^2/2... ) with indefinite mixed form: M = x^2 - y^2, Vbar = (x^2+y^2)^2
    # final list needs M >= 0 for all x,y, or M < 0 for all: here neither, so it rejects.
    # V = (h^2 + M/2)^2 + (x^2+y^2)^2 - M^2/4 >= (h^2+M/2)^2 + 3/4 (x^2+y^2)^2 > 0.
    lH20, lH02, lH11 = F(1), F(-1), F(0)
    c1 = lH20 >= 0 and lH02 >= 0 and 4*lH20*lH02-lH11**2 >= 0
    c2 = lH20 < 0 and lH02 < 0 and 4*lH20*lH02-lH11**2 > 0
    assert not c1 and not c2
    print("two singlets: final list rejects h^4 + h^2(x^2-y^2) + (x^2+y^2)^2, which is positive (sum of squares)")

# ---------- 7. general 331, 2001.08550 ---------------------------------------------------------
def copos3(A):
    a, b, c = A[0][0], A[1][1], A[2][2]; s = [math.sqrt(x) for x in (a, b, c)]
    p, q, r = s[0]*s[1]+A[0][1], s[0]*s[2]+A[0][2], s[1]*s[2]+A[1][2]
    if min(p, q, r) < 0: return -1
    return s[0]*s[1]*s[2]+A[0][1]*s[2]+A[0][2]*s[1]+A[1][2]*s[0]+math.sqrt(2*p*q*r)
def check_331():
    # all zeta' > 0. The last sentence of sect. 3 asks for Q-tilde_1..4 and Q-hat only, not V_R itself.
    lam, lp, z = F(1), F(-6, 5), F(1)
    pair = {0: (0, 1), 1: (0, 2), 2: (1, 2)}
    def Q(on):
        A = [[lam if i == j else F(0) for j in range(3)] for i in range(3)]
        for k, (i, j) in pair.items(): A[i][j] = A[j][i] = (lp+(z if k in on else 0))/2
        return A
    tild = [Q(s) for s in ((0, 2), (1, 2), (0, 1), (0, 1, 2))]
    hat = [[lam+z/4 if i == j else lp/2+z/4 for j in range(3)] for i in range(3)]
    print("331: copositivity margins of Q-tilde_1..4:", [round(copos3(A), 3) for A in tild], " Q-hat:", round(copos3(hat), 3),
          " V_R alone:", round(copos3(Q(())), 3))
    # three aligned triplets rho=eta=chi=(0,0,1): V4 with zeta = -zeta', lam_ij = lam' + zeta'
    v = 3*lam+3*(lp+z)+3*(-z)
    print("331: aligned fields rho=eta=chi: V4 =", v); assert v < 0 and all(copos3(A) > 0 for A in tild+[hat])

if __name__ == "__main__":
    check_alrm(); random_alrm(); field_test_alrm(); check_lr(); check_2hdm(); check_341(); check_scot(); check_singlets(); check_331()
