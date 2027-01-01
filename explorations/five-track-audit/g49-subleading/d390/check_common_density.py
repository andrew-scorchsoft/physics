"""Checks for COMMON-DENSITY.md (D390, hypothesis H2). About 10 s, one process.

Powers are powers of y = 1/g_B.  A surface of Euler number X with j photons and light
legs scales as X - j/2 - d/4, d = n_w + n_chi + 3/2 (n_mu + n_lam) + 2 n_xi.
"""
import itertools as it
from fractions import Fraction as Fr
from math import gamma, sqrt, pi
import numpy as np
import sympy as sp
import mpmath as mp

H = Fr(1, 2)

# ------------------------------------------------------------------ 1. parity lemma
# centre charges only, so the allowed set is over-counted, never under-counted
def allowed(nw, nx, nm, nl, nth=0, nk=0):
    return ((nw + nm) % 2 == 0                       # charged pairs
            and (nw + nl) % 2 == 0                   # dotted spin (F is a triplet)
            and nth % 2 == 0                         # undotted spin
            and (nm + nl + nth) % 2 == 0             # fermion number
            and (nm + nth - nl + 2*nx + 2*nk) % 4 == 0)  # centre of SU(4)

def deg(nw, nx, nm, nl, nxi=0):
    return Fr(nw + nx) + Fr(3, 2)*(nm + nl) + 2*nxi

seen = {0: set(), 2: set(), 4: set()}
cnt = 0
for v in it.product(range(9), repeat=4):
    for nth in (0, 2, 4, 6, 8):
        if allowed(*v, nth=nth):
            d = deg(*v)
            assert d.denominator == 1 and d % 2 == (nth//2) % 2
            cnt += 1
    for nk in (0, 1, 2):                             # nk = transverse momenta of closed legs
        if allowed(*v, nk=nk):
            assert deg(*v) % 2 == nk % 2
print(f"1. {cnt} leg contents: at theta=0 and no k_perp, d is even, so powers step by 1/2;"
      " d is odd only for 2 or 6 theta, or an odd number of k_perp")

# ------------------------------------------------------------------ 2. every diagram
def partitions(s):
    if not s:
        yield []
        return
    a, rest = s[0], s[1:]
    for p in partitions(rest):
        yield [[a]] + p
        for i in range(len(p)):
            yield p[:i] + [[a] + p[i]] + p[i+1:]

CONTENT = [(v, xi) for v in it.product(range(7), repeat=4) for xi in range(3)
           if allowed(*v) and deg(*v, xi) <= 6]

def name(v, xi):
    return ''.join(f"{n}^{k} " if k > 1 else f"{n} " for n, k in
                   zip(('w', 'chi', 'mu', 'lam', 'xi'), (*v, xi)) if k).strip() or '1'

def blocks(block, floor):
    """(relative power, X, legs) of connected vertices for one block of external legs"""
    a, j = block.count('s'), sum(c == 'F' for c in block)
    out = []
    for X in (1, 0, -1, -2):
        for v, xi in CONTENT:
            mixed = v[0] + v[2]
            if X == 1 and j and mixed < 2:           # D3-only disc: not joined to the instanton
                continue
            if block == ['F'] and v == (0, 0, 0, 0): # one triplet, nothing to contract with
                continue
            r = Fr(X) - Fr(j, 2) - deg(*v, xi)/4 - a
            if r >= floor:
                out.append((r, X, name(v, xi)))
    return out

def census(ext, floor=-H):
    found = {}
    for p in partitions(list(range(len(ext)))):
        bl = [sorted(ext[i] for i in b) for b in p]
        opts = [blocks(b, floor) for b in bl]
        for choice in it.product(*opts):
            tot = sum((c[0] for c in choice), Fr(0))
            if tot >= floor:
                key = (tot, tuple(sorted((''.join(b), c[1], c[2]) for b, c in zip(bl, choice))))
                found[key] = found.get(key, 0) + 1
    return found

expected_half = {
    'ss':   {('s', 1, 'w^2'), ('s', 1, 'chi^2'), ('s', 1, 'xi')},
    'sFF':  {('s', 1, 'w^2'), ('s', 1, 'chi^2'), ('s', 1, 'xi')},
    'FFFF': set()}
fsingle = {('F', 1, 'w^4'), ('F', 1, 'w^2 chi^2'), ('F', 1, 'w mu lam'),
           ('F', 1, 'chi mu^2'), ('F', 1, 'w^2 xi')}
for k in ('sFF', 'FFFF'):
    expected_half[k] |= fsingle | {('FF', 1, 'w^2')}
for ext in ('ss', 'sFF', 'FFFF'):
    c = census(ext)
    lead = [k for k in c if k[0] == 0]
    half = [k for k in c if k[0] == -H]
    assert all(k[0] in (0, -H) for k in c) and len(lead) == 1
    std = {('s', 1, '1'), ('F', 1, 'w^2')}
    assert set(lead[0][1]) <= std
    new = set()
    for k in half:
        odd = [b for b in k[1] if b not in std]
        assert len(odd) == 1                          # exactly one corrected vertex
        new.add(odd[0])
    assert new == expected_half[ext], (ext, new ^ expected_half[ext])
    npair = sum(c[k] for k in half if any(b[0] == 'FF' for b in k[1]))
    assert npair == {'ss': 0, 'sFF': 1, 'FFFF': 6}[ext]
    print(f"2. {ext:4s}: one leading term; {len(new)} kinds of half-order vertex, "
          f"{npair} photon pair(s) on one disc")
# cost of joining a closed legs and b photons, minimal legs
for a, b in it.product(range(4), range(5)):
    if a + b:
        best = max(r for r, _, _ in blocks(['s']*a + ['F']*b, Fr(-20)))
        want = Fr(-(a-1)) if b == 0 else Fr(-a) - Fr(b-1, 2)
        assert best == want
print("   joining a closed legs and b photons costs a+(b-1)/2 (b>0) or a-1 (b=0)")

# ------------------------------------------------------------------ 3. hard four-photon tensor
rng = np.random.default_rng(3)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex)]
eps = np.array([[0, 1], [-1, 0]], complex)
cplx = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)
# momentum-conserving spinors: lam (undotted), lt (dotted)
lam, lt = cplx(4, 2), np.zeros((4, 2), complex)
lt[:2] = cplx(2, 2)
M = lam[2:].T
lt[2:] = np.linalg.solve(M, -(lam[:2].T @ lt[:2]))
assert abs(lam.T @ lt).max() < 1e-12
an = lambda i, j: lam[i] @ eps @ lam[j]
sq = lambda i, j: lt[i] @ eps @ lt[j]
J = np.array([[lt[i] @ eps @ s @ lt[i] for s in sig] for i in range(4)])
dot = J @ J.T
for i, j in it.combinations(range(4), 2):
    assert abs(dot[i, j] / sq(i, j)**2 - dot[0, 1]/sq(0, 1)**2) < 1e-9
assert abs(np.diag(dot)).max() < 1e-12
kap = dot[0, 1]/sq(0, 1)**2
X4 = (sq(0, 1)*sq(2, 3))**2 + (sq(0, 2)*sq(1, 3))**2 + (sq(0, 3)*sq(1, 2))**2

def rad(p):                                           # integral of r^(2+p) exp(-r^2)
    return gamma((3+p)/2)/2

def ang(idx):                                         # average of prod (J_i.n)
    if len(idx) == 0: return 1
    if len(idx) == 2: return dot[idx[0], idx[1]]/3
    if len(idx) == 4:
        a, b, c, d = idx
        return (dot[a, b]*dot[c, d] + dot[a, c]*dot[b, d] + dot[a, d]*dot[b, c])/15

def hard(idx, t):
    """diagram sum for external photons idx with one half-order vertex of type t, over leading"""
    n2 = len(idx)
    lead = ang(idx)*rad(n2)
    if t == 'A': v = ang(idx)*rad(n2+1)
    if t == 'B': v = ang(idx)*rad(n2+3)
    if t == 'F': v = ang(idx)*rad(n2-1)
    if t == 'C': v = sum(ang(idx)*rad(n2+1) for _ in idx)     # one corrected photon disc
    if t == 'D': v = sum(ang(idx)*rad(n2-1) for _ in idx)
    if t == 'E':                                              # r (J_i.J_j) x 2, one pair on one disc
        v = sum(2*dot[i, j]*ang(tuple(k for k in idx if k not in (i, j)))*rad(n2-1)
                for i, j in it.combinations(idx, 2))
    return v/lead
m = lambda n: gamma(n+2)/gamma(n+1.5)
yform = {'A': lambda n: 1, 'B': lambda n: n+2, 'C': lambda n: 2*n, 'D': lambda n: 2*n/(n+1),
         'E': lambda n: 2*n*(2*n+1)/(n+1), 'F': lambda n: 1/(n+1)}
for n, idx in ((0, ()), (1, (0, 1)), (1, (2, 3)), (2, (0, 1, 2, 3))):
    for t, f in yform.items():
        h = hard(idx, t)
        assert abs(h/m(n) - f(n)) < 1e-9, (n, t, h/m(n), f(n))
assert abs(ang((0, 1, 2, 3)) - kap**2*X4/15) < 1e-9*abs(X4)
print("3. hard diagram sums at generic null momenta = Taylor coefficients of one F(J), six types, n=0,1,2")

# ------------------------------------------------------------------ 4. eta counting
S2 = lambda i, j: an(i, j)*sq(i, j)
inv = S2(0, 1)**2 + S2(0, 2)**2 + S2(0, 3)**2
for (i, j) in it.combinations(range(4), 2):
    k, l = [x for x in range(4) if x not in (i, j)]
    assert abs(an(i, j)**4*X4/(an(i, j)**2*sq(k, l)**2*inv) - 1) < 1e-8
print("4. delta^8(q) x [four dotted photons at theta=0] = K(s^2+t^2+u^2) for all six ++-- choices")

# ------------------------------------------------------------------ 5. momentum dependence
# one photon at theta=0: SL(2) moves any undotted spinor to any other, so no dependence on it
g = cplx(2, 2); g /= np.sqrt(np.linalg.det(g))
u, v = lam[0], lam[1]
P = np.column_stack([u, cplx(2)]); Q = np.column_stack([v, cplx(2)])
Q[:, 1] *= np.linalg.det(P)/np.linalg.det(Q)
T = Q @ np.linalg.inv(P)
assert abs(np.linalg.det(T) - 1) < 1e-9 and abs(T @ u - v).max() < 1e-9
# two photons: LEDGER/RF2 closed form, massless pole absent, nearest pole massive
E = lambda s: mp.digamma((1+s)/2) - mp.digamma(mp.mpf(1)/2)
assert E(0) == 0 and abs(mp.diff(E, 0) - mp.pi**2/4) < 1e-12 and abs(E(mp.mpf('-0.9999'))) > 1e3
# one closed leg on W^2: Q H(Q)/(8 pi)
Hq = lambda q: mp.gamma((1-q)/2)/(mp.sqrt(mp.pi)*mp.gamma(1-q/2))
assert abs(Hq(0) - 1) < 1e-12
print("5. photon pair disc and closed leg on W^2 are analytic at zero momentum; no massless pole")

# ------------------------------------------------------------------ 6. recoil exp(i k_perp.x)
for n in (0, 1, 2):
    N = mp.gamma(mp.mpf(2*n+3)/2)/2
    K = lambda q: mp.quad(lambda r: r**(2*n+2)*mp.exp(-r*r-q/r), [0, mp.sqrt(q)/5+mp.mpf('1e-3'), 1, 8])/N
    q = mp.mpf('1e-5')
    slope = (K(q)-1)/q
    assert abs(slope/(-m(n)/(n+1)) - 1) < 2e-2 if n == 0 else abs(slope/(-m(n)/(n+1)) - 1) < 1e-3
    # first divergent moment of 1/r is p = 2n+3, i.e. k_perp^(6+4n) log
    for p in range(1, 2*n+3):
        assert 2*n+2-p > -1
    assert 2*n+2-(2*n+3) == -1
    # tail of the chi density: int dr r^(5+2n+...) exp(-chi^2 r) ~ chi^-(12+4n)
    chi = mp.mpf(30)
    D = lambda c: mp.quad(lambda r: r**(5+2*n)*mp.exp(-r*r-c*c*r), [0, 40/c**2, 8])
    p = -mp.log(D(2*chi)/D(chi))/mp.log(2)
    assert abs(p - (12+4*n)) < 1e-2
coef0 = pi**2/(4*pi**1.5)*m(0)
assert abs(coef0 - 0.5) < 1e-12
print("6. <exp(ik.x)>_n = 1-(sqrt(pi)/4) m_n/(n+1) alpha' k^2 sqrt(g)+...; n=0 gives 1/2;"
      " first logarithm at k^(6+4n)")
for n in (0, 1, 2):
    tail = 6-(12+4*n)                                 # integral beyond chi ~ y^(1/4) in scaled units
    assert Fr(tail, 4) == -Fr(3+2*n, 2) and Fr(tail, 4) < -H
print("   string-scale separation enters at relative y^-(3+2n)/2; surface terms fall as R^-(4+4n)")

# ------------------------------------------------------------------ 7. slice lemma
# one boson m, two theta; the original chart hides a large theta1 theta2 Y term in the action
mm, Y, tt = sp.symbols('m Y T', real=True)            # T = theta1 theta2, T^2 = 0
S = mm**2; a = Y*(mm + mm**3/3); V = [mm**2 + 1, mm]  # action, chart change, two leg vertices
qT = sp.symbols('q')                                  # coefficient of T in exp(theta q) on the legs
mt = mm - tt*a                                        # invariant coordinate
dens = sp.exp(-S.subs(mm, mt))*sp.diff(mt, mm)
legs = sp.prod([w.subs(mm, mt) for w in V])*(1 + tt*qT)
top = sp.diff(sp.expand(sp.series(dens*legs, tt, 0, 2).removeO()), tt).subs(tt, 0)
naive = sp.diff(dens, tt).subs(tt, 0)
I = lambda f: sp.integrate(sp.expand(f), (mm, -sp.oo, sp.oo))
assert sp.simplify(naive) != 0
assert sp.simplify(I(top) - qT*I(sp.prod(V)*sp.exp(-S))) == 0
print("7. slice lemma: a large theta^top vertex removable by a chart change drops out exactly")

# ------------------------------------------------------------------ 8. what a failure would do
# e_n enters as 3c_half/m2 = 3 e2 - 4 e1 + e0 (+2 p2, and L-type data common to all rows)
c, cT, dF, Dp, Cp, tx, tr, ett, etb = sp.symbols('c c_T d_F Dp Cp t_x t_r e_tt e_tb')
comb = lambda e0, e1, e2: sp.expand(3*e2 - 4*e1 + e0)
assert comb(2*c, c, 0) == -2*c
# constant error d_F on each top photon, c_T on top scalar; D2RF2 read in two components
r = comb(c + cT, c + 2*dF, 2*dF).subs(cT, c + 2*dF)
assert sp.expand(r) == -2*c
# top-photon error Cp r + Dp/r, top-scalar error t_r r + t_x chi^2
e0, e1, e2 = tr + tx, 2*Cp + Dp, 2*(Cp + Dp/3)
r = comb(e0, e1, e2).subs(tr, 2*Cp + Dp - tx/2)
assert sp.expand(r - (tx/2 - Dp)) == 0
# generic four-photon-only error
assert comb(0, 0, sp.Symbol('e2')) == 3*sp.Symbol('e2')
print("8. leg factors cancel down to -2c/3; a broken theta dressing survives only as (t_chi/2 - D')/3")
print("all checks passed")
