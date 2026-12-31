"""Checks for G3ROW.md. Claude, separate agent. One process, a few seconds.
Needs numpy and sympy. Imports nothing else from the repository."""
import itertools
from fractions import Fraction as Fr
import numpy as np
import sympy as sp

def ok(name, cond):
    print(("PASS  " if cond else "FAIL  ") + name)
    assert cond, name

# ---------------------------------------------------------------- 1. tower
y, x, chi = sp.symbols('y x chi', positive=True)
# charge-one parts of E0, E1, E2 (2612.27028 (3.23), (3.61), (3.62)), q stripped.
# On P(y) q the raising operator 2 D_w = 2 i(y d_tau - i w/2) is
#   2 D_w (P q) = (y P' - 4 pi y P + w P) q      (d_tau = -(i/2) d_y on P)
raise_ = lambda P, w: sp.expand(y*sp.diff(P, y) - 4*sp.pi*y*P + w*P)
E = [sp.Integer(1)]
for w in range(8):
    E.append(raise_(E[-1], w))
ok("E1, E2 charge one = -4 pi y, 16 pi^2 y^2 - 8 pi y",
   E[1] == -4*sp.pi*y and sp.expand(E[2]-(16*sp.pi**2*y**2-8*sp.pi*y)) == 0)
gen = sp.series(sp.exp(4*sp.pi*y*x/(1+x)), x, 0, 9).removeO()
ok("exp[-2 pi y((1-x)/(1+x)-1)] = sum (-x)^k E_k/k!  through k=8",
   all(sp.expand(gen.coeff(x, k)-(-1)**k*E[k]/sp.factorial(k)) == 0 for k in range(9)))
# proof of the identity for any f(tau, taubar), taubar held fixed, z=-x
t, tb, z = sp.symbols('t tb z')
teff = (t-tb*z)/(1-z)
ok("PDE behind the identity: (1-z) d_z teff = (t-tb) d_t teff",
   sp.simplify((1-z)*sp.diff(teff, z)-(t-tb)*sp.diff(teff, t)) == 0)

# ------------------------------------- 2. exponentiation of independent discs
# leading charge one: coefficient * E_k(leading); 64 pi^2 stripped, (4.7),(4.10),(4.11)
cR2, cRG2, cG4 = Fr(1, 64), Fr(1, 2304), Fr(64, 63700992)
# exp(rho R + kappa G) has coefficients rho^2/2, rho kappa^2/2, kappa^4/24
rho2 = 2*cR2                      # rho^2
kap4 = (2*cRG2)**2/rho2           # kappa^4
ok("t8, t10, t12 coefficients exponentiate: kappa^4/24 = 64/63700992", kap4/24 == cG4)
lead = [sp.LC(sp.Poly(e, y)) for e in E[:3]]
ok("leading powers also: E1^2 = E0 E2 at leading order", sp.simplify(lead[1]**2-lead[0]*lead[2]) == 0)
ok("first connected remainder E0 E2/E1^2 - 1 = -1/(2 pi y)",
   sp.simplify(E[2]/E[1]**2-1+1/(2*sp.pi*y)) == 0)

# ------------------------------------------------- 3. which G3 legs feed theta^2
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
one = np.eye(2)
def kron(*a):
    r = np.eye(1)
    for b in a: r = np.kron(r, b)
    return r
g = []
for i in range(5):
    for s in (s1, s2):
        g.append(kron(*([s3]*i+[s]+[one]*(4-i))))
G11 = np.eye(32, dtype=complex)
for m in g: G11 = G11 @ m
G11 = G11*(-1j)**5 if np.allclose((G11*(-1j)**5) @ (G11*(-1j)**5), np.eye(32)) else G11*1j
C = np.eye(32, dtype=complex)       # C g_M = -g_M^T C, up to an overall choice
for m in g:
    if np.allclose(m.T, -m): C = C @ m
sg_ = 1 if np.allclose(C @ g[0], g[0].T @ C) else -1
assert all(np.allclose(C @ m, sg_*m.T @ C) for m in g)
brane, norm = range(4), range(4, 10)
g4 = g[0] @ g[1] @ g[2] @ g[3]     # squares to +1
assert np.allclose(g4 @ g4, np.eye(32))
def basis(P):
    u, s, _ = np.linalg.svd(P); return u[:, s > .5]
def bil(M, V): return V.T @ C @ M @ V
und = basis((np.eye(32)+G11)/2 @ (np.eye(32)+g4)/2)
ok("undotted theta: eight components", und.shape[1] == 8)
def g3(a, b, c_): return g[a] @ g[b] @ g[c_]
tab = {}
for idx in itertools.combinations(range(10), 3):
    nb = sum(i < 4 for i in idx)
    M = bil(g3(*idx), und)
    assert np.allclose(M, -M.T)
    tab.setdefault(nb, []).append(np.linalg.norm(M))
ok("theta gamma^{MNP} theta nonzero only for 0 or 2 brane legs",
   max(tab[1]+tab[3]) < 1e-12 and min(tab[0]+tab[2]) > .1)
# duality seen by the pure disc
pairs = [((0, 1), (2, 3)), ((0, 2), (3, 1)), ((0, 3), (1, 2))]
def dual(sgn, k, a):
    (p, q), (r, s) = pairs[k]
    return bil((g[p] @ g[q]+sgn*g[r] @ g[s]) @ g[a], und)
n = {sg: sum(np.linalg.norm(dual(sg, k, a)) for k in range(3) for a in norm) for sg in (1, -1)}
ok("two-brane-leg coupling sees one duality only", min(n.values()) < 1e-12 < max(n.values()))
seen = max(n, key=n.get)
# spin seen by dotted w: same chirality in SO(6), opposite g4
dot = basis((np.eye(32)+G11)/2 @ (np.eye(32)-g4)/2)
act = lambda sg, V: sum(np.linalg.norm((g[p] @ g[q]+sg*g[r] @ g[s]) @ V) for (p, q), (r, s) in pairs)
ok("undotted spinors carry the duality seen, dotted (w) the other",
   act(seen, und) > .1 and act(-seen, und) < 1e-10 and act(-seen, dot) > .1 and act(seen, dot) < 1e-10)
def pf(A):
    A = A.copy(); N = len(A)
    if N == 0: return 1
    return sum((-1)**(j-1)*A[0, j]*pf(np.delete(np.delete(A, [0, j], 0), [0, j], 1)) for j in range(1, N))
def berezin(Ms):
    r = 0
    for k in range(1, 5):
        for S in itertools.combinations(Ms, k): r += (-1)**(4-k)*pf(sum(S))
    return 16*r              # int d^8theta prod theta M_i theta
rng = np.random.default_rng(1)
def leg(sg):
    b, ka = rng.normal(size=3), rng.normal(size=6)
    return sum(b[k]*ka[i]*dual(sg, k, a) for k in range(3) for i, a in enumerate(norm))
val = berezin([leg(seen) for _ in range(4)])
ok("four brane-polarised G3 legs saturate theta^8 with no w at all", abs(val) > 1e-3)
ok("one leg of the w duality kills the pure-disc term",
   abs(berezin([leg(-seen)]+[leg(seen) for _ in range(3)])) < 1e-8)

# SO(4) content: may a triplet W^c multiply theta^2 G3 at zero extra derivatives?
def tens(a, b): return [abs(a-b)+2*k for k in range(int(min(a, b))+1)]
tt = [((0, 0), '10'), ((2, 0), '6')]                         # (2jL, 2jR; SO(6))
Greps = {((1, 1), '1'), ((2, 0), '6'), ((0, 2), '6'), ((1, 1), '15'), ((0, 0), '10'), ((0, 0), '10b')}
prod = {((l, r), R) for (l, rr), R in tt for r in tens(rr, 2)}
conj = {'10': '10b', '6': '6'}
ok("no singlet in theta^2 W^c G3 at minimum derivative order",
   not any(((l, r), conj[R]) in Greps for (l, r), R in prod))

# ------------------------------------------------- 4. photon exchange map
eps = np.zeros((4,)*4)
for p in itertools.permutations(range(4)):
    eps[p] = np.linalg.det(np.eye(4)[list(p)])
star = lambda F: np.einsum('abcd,cd->ab', eps, F)/2
d3 = lambda k, F: 1j*(np.einsum('a,bc->abc', k, F)+np.einsum('b,ca->abc', k, F)+np.einsum('c,ab->abc', k, F))
rf = lambda: (lambda a: a-a.T)(rng.normal(size=(4, 4))+1j*rng.normal(size=(4, 4)))
Y, X = 1.7, .37; tau = X+1j*Y
k = rng.normal(size=4); B, C2 = rf(), rf()
wedge = lambda A: 1j*(np.outer(k, A)-np.outer(A, k))
eom = lambda F: d3(k, Y*star(F)-1j*X*F-1j*C2).ravel()
r0 = eom(B); J = np.array([eom(B+wedge(e))-r0 for e in np.eye(4)]).T
A, *_ = np.linalg.lstsq(J, -r0, rcond=None); F = B+wedge(A)
sd, asd = (F+star(F))/2, (F-star(F))/2; H, F3 = d3(k, B), d3(k, C2)
ok("Maxwell+WZ solved with mixing", np.linalg.norm(eom(F)) < 1e-9)
ok("d calF(asd) = -(i/2y)(F3+tau H);  d calF(sd) = (i/2y)(F3+taubar H)",
   np.allclose(d3(k, asd), -1j/(2*Y)*(F3+tau*H)) and np.allclose(d3(k, sd), 1j/(2*Y)*(F3+np.conj(tau)*H)))

# ------------------------------------------------- 5. grading and saturation
# The table S is an input, read off GG (4.22), (7.7) and section 4 above.
# per field: (theta number, W number, power of y in canonical Einstein fields, derivatives)
h_ = Fr(1, 2)
S = {'P': [(0, 0, 1, 0)], 'G': [(2, 0, h_, 1), (0, 1, h_, 0)], 'R': [(4, 0, Fr(0), 2)],
     'Gb': [(6, 0, -h_, 3), (4, 1, -h_, 2)], 'F+': [(0, 1, h_, 1)], 'F-': [(4, 1, -h_, 3)]}
def rows(fields):
    out = set()
    for c in itertools.product(*[S[f] for f in fields]):
        if sum(v[0] for v in c) == 8 and sum(v[1] for v in c) % 2 == 0:
            out.add((sum(v[1] for v in c)//2, sum(v[2] for v in c), sum(v[3] for v in c)))
    return out
ok("R^2, RG^2, G^4: only n=0, y^0, y^1, y^2, four derivatives",
   rows(['R']*2) == {(0, 0, 4)} and rows(['R', 'G', 'G']) == {(0, 1, 4)} and rows(['G']*4) == {(0, 2, 4)})
ok("D2RF2: n=1, y^0, six derivatives; D4F4: n=2, y^0, eight",
   rows(['R', 'F+', 'F-']) == {(1, 0, 6)} and rows(['F+', 'F+', 'F-', 'F-']) == {(2, 0, 8)})
ok("G^2 Gbar^2: only n=2, y^0, net four derivatives (nonlocal)", rows(['G', 'G', 'Gb', 'Gb']) == {(2, 0, 4)})
ok("local rows without G in the W channel obey derivatives = 4+2n",
   all(d == 4+2*n_ for f in itertools.combinations_with_replacement(['P', 'R', 'F+', 'F-'], 6)
       for n_, _, d in rows(f)))

# ------------------------------------------------- 6. half-order rows
# unknowns p0,p1,p2,cR,cG,cF  (cF = c(F+)+c(F-)), all in units eps*m_n
row = lambda n_, nR, nG, nF: [Fr(1, n_+1), Fr(n_, n_+1), Fr(n_*n_, n_+1), nR, nG, nF]
R2, RG2, G4, RF2, D4 = row(0, 2, 0, 0), row(0, 1, 2, 0), row(0, 0, 4, 0), row(1, 1, 0, 1), row(2, 0, 0, 2)
rk = lambda *r: sp.Matrix([[sp.Rational(Fr(a).numerator, Fr(a).denominator) for a in q] for q in r]).rank()
ok("RG^2 row = average of R^2 and G^4 rows", [2*a for a in RG2] == [a+b for a, b in zip(R2, G4)])
ok("G3 rows have no p1, p2", G4[1] == G4[2] == 0)
ok("protected rows: rank 3; D4F4 not in their span", rk(R2, RG2, G4, RF2) == 3 and rk(R2, RG2, G4, RF2, D4) == 4)
rem = [a-2*b+c for a, b, c in zip(D4, RF2, R2)]
ok("D4F4 - 2 D2RF2 + R2 = (p0-p1+p2)/3", rem == [Fr(1, 3), Fr(-1, 3), Fr(1, 3), 0, 0, 0])
ok("G^4 does not help even with every vertex correction set to zero",
   rk([1, 0, 0, 0, 0, 0], [Fr(1, 2)]*3+[0]*3, [Fr(1, 3), Fr(2, 3), Fr(4, 3), 0, 0, 0]) == 3)

# ------------------------------------------------- 7. flux with one-loop factor
j2, j4, lam, mu = sp.symbols('j2 j4 lam mu')
full = sp.expand(gen*(1+j2*x+j4*x**2))
eqs = []
for k_ in (1, 2):
    eqs += sp.Poly(sp.expand(full.coeff(x, k_)-(-1)**k_*E[k_]/sp.factorial(k_)), y).coeffs()
ok("x=b^2: only j2=j4=0", sp.solve(eqs, [j2, j4], dict=True) == [{j2: 0, j4: 0}])
xx = lam*x+mu*x**2                 # y-independent redefinition of the source
full = sp.expand(sp.series(gen.subs(x, xx)*(1+j2*x+j4*x**2), x, 0, 3).removeO())
eqs = []
for k_ in (1, 2):
    eqs += sp.Poly(sp.expand(full.coeff(x, k_)-(-1)**k_*E[k_]/sp.factorial(k_)), y).coeffs()
sol = sp.solve(eqs, [j2, j4, lam, mu], dict=True)
ok("source map lam b^2+mu b^4 allowed: still only j2=j4=mu=0, lam=1", sol == [{j2: 0, j4: 0, lam: 1, mu: 0}])

# ------------------------------------------------- 8. side check of the n=0 row
# transverse momentum K: int d^6x e^{iKx} gives exp(-pi^2 a'K^2/W0), SWY (2.22);
# a = 1/(16 pi^3 y) from SWY (2.23)-(2.24); weight W0^2 exp(-a W0^2).
a = 1/(16*sp.pi**3*y); r = sp.symbols('r', positive=True)
inv = sp.integrate(r*sp.exp(-a*r**2), (r, 0, sp.oo))/sp.integrate(r**2*sp.exp(-a*r**2), (r, 0, sp.oo))
light = sp.simplify(-sp.pi**2*inv*sp.sqrt(y))          # coefficient of a'K_E^2, a'K_s^2 = sqrt(y) a'K_E^2
# GG (7.1): Gamma(-T)Gamma(S)/Gamma(1-T+S) = -1/(ST) - zeta(2) - zeta(3)(T-S)+...,
# T=-a'K^2/4, S=-a'k_perp^2.  Charge one: zeta(2) y -> pi q, zeta(3) y^{3/2} -> 2 pi q
# (half of Z_1, Z_{3/2}; LSWY (3.11), (3.18) and the text after it).
T_, S_ = sp.symbols('T_ S_'); e_ = sp.symbols('e_')
lg = sum(sp.zeta(n_)/n_*((e_*T_)**n_+(-e_*S_)**n_-(e_*(T_-S_))**n_) for n_ in range(2, 4))
d_ = sp.expand(sp.series(sp.exp(lg), e_, 0, 4).removeO())
ok("disc expansion", sp.simplify(d_.coeff(e_, 2)-sp.zeta(2)*T_*S_) == 0
   and sp.simplify(d_.coeff(e_, 3)-sp.zeta(3)*T_*S_*(T_-S_)) == 0)
bess = 4*sp.pi*sp.sqrt(y)*sp.besselk(1, 2*sp.pi*y)*sp.exp(2*sp.pi*y)   # half of Z_{3/2}, m=1
ok("half of Z_{3/2} at charge one starts at 2 pi q", abs(sp.N(bess.subs(y, 10**6))-2*sp.pi.n()) < 1e-5)
ok("n=0: K_perp^2 term of the two-graviton amplitude, light integral = -1/2 = protected value",
   light == -sp.Rational(1, 2) == sp.Rational(2)*sp.Rational(-1, 4))
print("all passed")
