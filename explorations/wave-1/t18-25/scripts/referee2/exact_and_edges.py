"""Second referee: exact checks and edge cases for Theorems 1 and 3.
1. The unequal-triplet example of PROOF.md, rebuilt with exact fractions from the raw potential, and
   proof that all kind 1 and kind 2 directions are positive there.
2. Symbolic check of the closed form in Theorem 1, line 3, and its edges (d = 0, equality, l1 = |l2|).
3. Theorem 3 edges: r2 = 0, alpha3 = 0, P = 0, u = 0, T = 2 a0, r3 = 2 r1, checked on a fine grid.
4. Each of the three kinds is needed: a coupling set where it alone wins.
5. What happens for r4 non-zero (outside the theorem).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sympy as sp, numpy as np
R = sp.Rational; M = sp.Matrix
def V4(l1, r1, r2, r3, a1, a3, P, L, Rr):
    t = lambda m: m.trace(); x = t(P.H*P); A = t(L*L.H); B = t(Rr*Rr.H)
    return sp.nsimplify(l1*x**2+r1*(A**2+B**2)+r2*(abs(t(L*L))**2+abs(t(Rr*Rr))**2)+r3*A*B+a1*x*(A+B)
                        +a3*(t(P*P.H*L*L.H)+t(P.H*P*Rr*Rr.H)))
c = (R(34, 5), R(1), R(-19, 20), R(1, 4), R(-7, 2), R(5))
v = V4(*c, M([[0, 0], [0, 1]]), M([[0, R(43, 50)], [0, 0]]), M([[0, R(109, 50)], [R(93, 50), 0]]))
print("1. V4 =", v, "matches PROOF.md:", v == R(-12973787, 62500000))
s, u = sp.symbols("s u", nonnegative=True); l1, r1, r2, r3, a1, a3 = c
m = a1+a3/2; D = abs(a3)/2
for nm, g in (("one triplet", r1+r2*(1-s**2)), ("equal pair", (2*r1+r3+2*r2*(1-s**2))/4)):
    q = sp.Poly(sp.expand(4*l1*g-(m-D*s)**2), s)
    print(f"   {nm}: 4 l1 g - (m-Ds)^2 = {q.as_expr()}, discriminant {q.discriminant()} (u = 1 is worst since l2=l3=l4=0)")
# 2
G, d, b, cc = sp.symbols("G d b c", positive=True)
u0 = d*sp.sqrt(cc/(b*(G*b-d**2))); sub = {G: 2, b: R(1, 2), d: R(1, 3), cc: R(1, 5)}
h = sp.sqrt(G*(cc+b*u**2))-d*u
print("2. slope at u0:", sp.simplify(sp.diff(h, u).subs(u, u0).subs(sub)),
      " value minus closed form:", sp.simplify((h.subs(u, u0)-sp.sqrt(cc*(G-d**2/b))).subs(sub)))
rng = np.random.default_rng(0); w = 0; uu = np.linspace(0, 1, 200001)
for _ in range(300):
    L1 = rng.uniform(.1, 3); B = L1*rng.choice([rng.uniform(0, 1), 1e-6, 1-1e-6]); g = rng.uniform(.1, 3)
    dd = rng.choice([0, 1, .5, 2])*B*np.sqrt(g/L1)
    pr = np.sqrt((L1-B)*(g-dd**2/B)) if dd**2*L1 < g*B*B*(1-1e-12) else np.sqrt(L1*g)-dd
    w = max(w, abs((np.sqrt(g*(L1-B*(1-uu**2)))-dd*uu).min()-pr))
print(f"   closed form against a 1D grid, edges included: worst difference {w:.1e}")
# 3
def E(A, ss, B, t, r1, r2, r3, w): return r1*(A*A+B*B)+r2*((1-ss**2)*A*A+(1-t**2)*B*B)+r3*A*B-w*(ss*A+t*B)
S = np.linspace(0, 1, 401)
def kinds(T, r1, r2, r3, w):
    AA = np.linspace(T/2, T, 2001)[:, None]
    return (E(T, S, 0, 0, r1, r2, r3, w).min(), E(T/2, S, T/2, S, r1, r2, r3, w).min(), E(AA, S[None], T-AA, 1, r1, r2, r3, w).min())
def full(T, r1, r2, r3, w):
    A = np.linspace(T/2, T, 201)[:, None, None]; s_ = np.linspace(0, 1, 101)
    return E(A, s_[None, :, None], T-A, s_[None, None], r1, r2, r3, w).min()
worst = -9
for r2_ in (0, -.5, -1, .7):
    for r1_ in (.3, 1):
        for r3_ in (2*(r1_+r2_), 2*r1_, 2*r1_+r2_, -1, 3):
            for w_ in (0, .3, abs(r2_), 2*abs(r2_)):
                k = kinds(1., r1_, r2_, r3_, w_); worst = max(worst, min(k)-full(1., r1_, r2_, r3_, w_))
print(f"3. edge couplings: best kind minus full grid at most {worst:.1e} (a counterexample would be positive)")
# 4
for nm, a in (("kind 1", (1, .1, 5, .2)), ("kind 2", (1, .1, .5, .2)), ("kind 3", (1, -.8, .7, .65))):
    print(f"4. {nm}: r1,r2,r3,w = {a}, minima of kinds 1,2,3 = " + ", ".join(f"{k:.5f}" for k in kinds(1., *a)))
# 5  worst relative phase of the two Tr DD terms gives -2|r4| sqrt(1-s^2) sqrt(1-t^2) A B
def E4(A, ss, B, t, a, r4): return E(A, ss, B, t, *a)-2*r4*np.sqrt((1-ss**2)*(1-t**2))*A*B
sg = np.linspace(0, 1, 81); Ag = np.linspace(.5, 1, 81); best = (0, None)
for _ in range(1500):
    a = (1., rng.uniform(-1, 1), rng.uniform(-1, 4), rng.uniform(0, 2)); r4 = rng.uniform(0, 2)
    f = E4(Ag[:, None, None], sg[None, :, None], 1-Ag[:, None, None], sg[None, None], a, r4).min()
    k = min(E(1., S, 0, 0, *a).min(), E4(.5, S, .5, S, a, r4).min(), E(np.linspace(.5, 1, 401)[:, None], S[None], np.linspace(.5, 0, 401)[:, None], 1, *a).min())
    if k-f > best[0]: best = (k-f, np.round((*a, r4), 3), f, k)
print("5. r4 non-zero, T = 1: largest gap between the best kind and the true minimum:", best)
# the same point on raw matrices, all kinds free to choose phase and orientation
from theorem3_brute import full_min, class_min
c = np.array([1, -.824, .734, .034, -.565, 1.13]); P = np.diag([0, 1.]).astype(complex); rng = np.random.default_rng(1)
f = full_min(c, P, 1., rng, 20)[0]
k = min(class_min(c, P, 1., kk, rng, 8, "3-point") for kk in ("1L", "1R", "2", "3L", "3R"))
print(f"   raw matrices, P=diag(0,1), T=1, r1,r2,r3,r4,alpha1,alpha3 = {c}: true minimum {f:.5f}, best kind {k:.5f}")
