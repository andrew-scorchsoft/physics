"""Checks for REVIEW-AXION.md (D391 hostile review of the axion-shift Ward identity). One process, a few seconds."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import itertools
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
import mpmath as mp

# ---------------------------------------------------------------- 1. zero-momentum RR complex in H~ (picture -3/2,-3/2)
# Level-zero BRST operator on forms x polynomials x {1,c0+} x beta^m betabar^n:
#   Q = c0 Box + (gamma G + gbar Gb) - b0 (gamma^2 + gbar^2),  G = d+delta, Gb = i(d-delta),  gamma = d/d(beta).
# World-sheet ghost number 2 + c - (m+n); conserved weight w = deg - (m+n) + 2c. Chirality is not imposed.
def monos(d, deg):
    if deg < 0: return []
    return [e for e in itertools.product(range(deg+1), repeat=d) if sum(e) == deg]
def diff(v, mu):
    out = {}
    for (c, f, e, m, n), a in v.items():
        if e[mu]:
            l = list(e); l[mu] -= 1
            k = (c, f, tuple(l), m, n); out[k] = out.get(k, 0) + a*e[mu]
    return out
def wedge(v, mu, up):
    out = {}
    for (c, f, e, m, n), a in v.items():
        has = f >> mu & 1
        if bool(has) == up: continue
        s = (-1)**(bin(f & ((1 << mu)-1)).count('1') + c)      # c0 anticommutes with the gamma matrices
        out[(c, f ^ (1 << mu), e, m, n)] = s*a
    return out
def add(*vs):
    o = {}
    for v, s in vs:
        for k, a in v.items(): o[k] = o.get(k, 0) + s*a
    return {k: a for k, a in o.items() if a != 0}
def Qop(v, d):
    D = [diff(v, mu) for mu in range(d)]
    up = add(*[(wedge(D[mu], mu, True), 1) for mu in range(d)])
    dn = add(*[(wedge(D[mu], mu, False), 1) for mu in range(d)])
    G, Gb = add((up, 1), (dn, 1)), add((up, 1j), (dn, -1j))
    out = {}
    def put(k, a): out[k] = out.get(k, 0) + a
    for (c, f, e, m, n), a in G.items():
        if m: put((c, f, e, m-1, n), a*m)
    for (c, f, e, m, n), a in Gb.items():
        if n: put((c, f, e, m, n-1), a*n)
    for mu in range(d):
        for (c, f, e, m, n), a in diff(D[mu], mu).items():
            if c == 0: put((1, f, e, m, n), a)
    for (c, f, e, m, n), a in v.items():
        if c == 1:
            if m > 1: put((0, f, e, m-2, n), -a*m*(m-1))
            if n > 1: put((0, f, e, m, n-2), -a*n*(n-1))
    return {k: a for k, a in out.items() if abs(a) > 1e-12}
def basis(d, gh, w):
    B = []
    for c in (0, 1):
        t = 2 + c - gh
        if t < 0: continue
        for e in monos(d, w + t - 2*c):
            for f in range(2**d):
                for m in range(t+1): B.append((c, f, e, m, t-m))
    return B
def rank_image(d, w, gh=2):
    B1, B2 = basis(d, gh-1, w), basis(d, gh, w)
    ix = {b: i for i, b in enumerate(B2)}
    M = np.zeros((len(B2), len(B1)), complex)
    for j, b in enumerate(B1):
        q = Qop({b: 1}, d)
        assert all(abs(a) < 1e-9 for a in Qop(q, d).values()), "Q^2"
        for k, a in q.items(): M[ix[k], j] = a
    return M, ix
for d in (2, 3, 4):
    M, ix = rank_image(d, 1)
    z = (0,)*d
    def inimage(vec):
        b = np.zeros(len(ix), complex)
        for k, a in vec.items(): b[ix[k]] = a
        r = np.linalg.lstsq(M, b, rcond=None)[0]
        return np.linalg.norm(M@r-b) < 1e-8
    # constant rank-zero states c0 beta and c0 betabar: one combination exact, the other (the real axion constant) is not
    res = [inimage({(1, 0, z, 1, 0): 1, (1, 0, z, 0, 1): s}) for s in (1j, -1j)]
    assert sorted(res) == [False, True], (d, res)
    assert not Qop({(1, 0, z, 1, 0): 1}, d)
    # every constant rank-two companion (both chirality combinations) IS exact, with x-linear gauge parameters
    for f in range(2**d):
        if 0 < bin(f).count('1') < d and bin(f).count('1') % 2 == 0:
            for sgn in (1j, -1j): assert inimage({(1, f, z, 1, 0): 1, (1, f, z, 0, 1): sgn})
    # ghost number 3 (where MSV use the theorem) is trivial
    for w3 in (2, 3) if d < 4 else (2,):
        M3, ix3 = rank_image(d, w3, 3); assert np.linalg.matrix_rank(M3, tol=1e-8) == len(ix3)
    coh = len(ix) - np.linalg.matrix_rank(M, tol=1e-8)
    print(f"d={d}: ghost-number-2 zero-momentum cohomology at weight 1 has dimension {coh}; constant axion not exact")

# ---------------------------------------------------------------- 2. Agmon numbers
N, A0, A1, A2, y = sp.symbols('N A0 A1 A2 y')
sol = sp.solve(sp.Poly(A0*N*(N-1)/2 + N*A1 + A2 - (sp.Rational(3,256) - (N-4)*(N-5)/64), N).coeffs(), [A0, A1, A2])
assert sol == {A0: -sp.Rational(1,32), A1: sp.Rational(1,8), A2: -sp.Rational(77,256)}
assert sol[A1] + 4*sol[A0] == 0                      # a soft delta-tau on the neutral four-point amplitude: no O(1/y) correction
x, k, w = sp.symbols('x k w', real=True); t2 = sp.Symbol('y', positive=True)
F = t2**w*sp.exp(2*sp.pi*sp.I*(x+sp.I*t2))           # leading charge-one weight (w,-w) form at fixed Planck scale
dtau  = (sp.diff(F, x) - sp.I*sp.diff(F, t2))/2; dtaub = (sp.diff(F, x) + sp.I*sp.diff(F, t2))/2
DF, DbF = sp.I*t2*dtau + w*F/2, -sp.I*t2*dtaub - w*F/2
ax, dil = sp.simplify((DF-DbF)/F), sp.simplify((DF+DbF)/F)
assert sp.simplify(ax - (-2*sp.pi*t2 + w)) == 0 and sp.simplify(dil - (-2*sp.pi*t2 + w)) == 0
# NLO shift C^(N+1)-C^(N) = -w/32 with w=N-4: half connection (axion), half power of y (dilaton)
assert sp.simplify(sp.pi/16*(DF/F + 2*sp.pi*t2)/(-2*sp.pi) + w/32) == 0
# kappa^1 exchange couples to delta-tau_2 only. In units a = g_c^2 C: real pairs 11,22,12 and the geometric target 2k^2y^2 Hess(2 pi i tau)
a = 1; A11, A22_disc, kap = 4*a, -8*a, 4*a
hess = lambda i, j: {('x','x'): 2*sp.pi*t2, ('y','y'): -2*sp.pi*t2}[(i, j)]
unit = 2*sp.pi*t2/4                                   # 2 kappa^2 y^2 Hess_xx = 4 pi kappa^2 y = 4a
assert hess('x','x')/unit == A11 and hess('y','y')/unit == A22_disc + kap
assert A11 - kap == 0 != A11                          # completing kappa^1 exchange to (delta-tau)^2 would kill the correct axion-axion contact

# ---------------------------------------------------------------- 3. soft axion on a hard photon leg: finite, direction independent, O(q) remainder
rng = np.random.default_rng(3)
def null(n=4):
    v = rng.normal(size=n) + 1j*rng.normal(size=n); v[-1] = 1j*np.sqrt(np.sum(v[:-1]**2)); return v
eps = np.zeros((4,)*4)
for p in itertools.permutations(range(4)):
    eps[p] = np.linalg.det(np.eye(4)[list(p)])
def dual(F): return np.einsum('abcd,cd->ab', eps, F)/2
for sgn in (1, -1):
    kk = null(); n1 = null(); 
    while True:
        e = rng.normal(size=4) + 1j*rng.normal(size=4); e = e - n1*(e@kk)/(n1@kk)
        F0 = 1j*(np.outer(kk, e) - np.outer(e, kk)); F0 = (F0 + sgn*dual(F0))/2
        if np.linalg.norm(F0) > .1: break
    assert np.linalg.norm(kk@F0) < 1e-9 and np.linalg.norm(dual(F0) - sgn*F0) < 1e-9
    for trial in range(4):                            # y d_m f^{mn} = -i d_m(dx) Fdual^{mn}; q generic complex, several directions
        q = null(); errs = []
        for s in (1e-3, 1e-4):
            P = kk + s*q; J = -1j*(1j*s*q)@dual(F0)   # y=1, dx=1;  i P_m f^{mn} = J^n, Lorenz: -P^2 A = J
            A = -J/(P@P); f = 1j*(np.outer(P, A) - np.outer(A, P))
            errs.append(np.linalg.norm(f + 0.5j*sgn*F0)/np.linalg.norm(F0))
        assert errs[1] < .2*errs[0] and errs[1] < 5e-2, errs

# ---------------------------------------------------------------- 4. uniform convergence of every retained polynomial vertex
# I = int d^4w d^6chi d^8lam d^8mu  w^b chi^d lam^l mu^m exp(-a (ww)^2 - chi^2 ww + w mu lam + chi mu mu).
# Rescaling w->sw, chi->chi/s, mu->s^(1/2)mu, lam->s^(-3/2)lam leaves all but the quartic invariant, so with r = ww
#   I ~ int dr r^E exp(-a r^2),  E = 2 + b/2 - d/2 + m/4 - 3l/4 = 2 + (b+m) - W/2,  W = b + d + 3(l+m)/2.
def E_exp(b, d, l, m): return 2 + Fr(b, 2) - Fr(d, 2) + Fr(m, 4) - Fr(3*l, 4)
def E_direct(b, d, l, m):                              # independent: count Yukawas and chi-masses after Berezin saturation
    Y, nm = 8-l, Fr(l-m, 2)
    return 1 + Fr(b+Y, 2) - 3 - Fr(d, 2) - nm/2       # d^4w ~ r dr, int d^6chi |chi|^p e^{-chi^2 r} ~ r^{-3-p/2}
cnt = 0
for l in range(0, 9):
    for m in range(l % 2, l+1, 2):
        for b in range(0, 21):
            for d in range(0, 21):
                W = b + d + Fr(3*(l+m), 2)
                assert E_exp(b, d, l, m) == E_direct(b, d, l, m) == 2 + b + m - W/2; cnt += 1
assert E_exp(8, 0, 0, 0) == 6                          # SWY (wint): W0^6
# order count: a connected surface of Euler number X with fields of weight W is y^(X - W/4), alpha' k^2 ~ y^(1/2).
# At hard order k^(8+P) and relative g^(rho/2):  sum X - W/4 + P/4 = 2 - rho/2;  each hard component has b+m >= 2X.
worst = {}
for rho in range(0, 8):
    for P in range(0, 5):
        lo = None
        for X in range(-2, 5):
            W = 4*X - 8 + 2*rho + P
            if W < 0: continue
            for l in range(0, 9):
                for m in range(l % 2, l+1, 2):
                    rest = W - Fr(3*(l+m), 2)
                    if rest < 0 or rest.denominator != 1: continue
                    for b in range(0, int(rest)+1):
                        if b + m < 2*X or (b+m) % 2: continue
                        e = E_exp(b, int(rest)-b, l, m); lo = e if lo is None else min(lo, e)
        if lo is not None:
            assert lo >= 6 - rho - Fr(P, 2); worst[rho, P] = lo
print("monomials checked:", cnt, " worst E at (rho,P):", {k: str(v) for k, v in worst.items() if k in [(0,0),(1,0),(1,1),(3,1)]})
# isolated axion disk q^P_a D^.. : W_a = 2 rho_a + P_a, b+m>=0, so E drops by at most rho_a + P_a/2 (same formula)

# ---------------------------------------------------------------- 5. explicit moments, M^2 = sqrt(y)/alpha'
mp.mp.dps = 20; Y = mp.mpf(7); alp = mp.sqrt(Y); aa = 1/(16*mp.pi**3*Y)        # units M=1;  a = alpha'^2 g_YM^2/2
def mom(p_chi, p_r, E=6):                              # < |chi|^p r^q >
    f = lambda r: mp.gamma(3+mp.mpf(p_chi)/2)/2*r**(E - mp.mpf(p_chi)/2 + p_r)*mp.exp(-aa*r*r)
    hi = 12/mp.sqrt(aa)
    return mp.quad(f, [0, hi/8, hi/4, hi/2, hi])/mp.quad(lambda r: r**E*mp.exp(-aa*r*r), [0, hi/8, hi/4, hi/2, hi])
Dabs = 2*mp.pi*mp.sqrt(alp)*mom(1, 0); D2 = 4*mp.pi**2*alp*mom(2, 0)
assert abs(Dabs - 2*mp.pi*(16*mp.pi**3)**(-mp.mpf(1)/4)*mp.gamma(mp.mpf(13)/4)/2) < 1e-8
assert abs(D2/12 - mp.mpf(4)/15) < 1e-8 and abs(alp/(8*mp.pi*Y)*mom(0, 1) - mp.mpf(8)/5) < 1e-8
assert abs(mom(-2, 0) - mom(0, 1)/2) < 1e-6            # 1/chi^2 average = r/2 : closed 1/D^2 versus mixed disk ww
h_half = mp.sqrt(Y)*mom(2, 0); hD = mp.sqrt(Y)*2*mp.pi*mp.sqrt(alp)*mom(3, 0)
g0 = (16*mp.pi**3)**(-mp.mpf(1)/2)
assert abs(h_half - 6*g0/mp.gamma(3.5)) < 1e-8
assert abs(hD - 2*mp.pi*mp.gamma(4.5)/2*(16*mp.pi**3)**(-mp.mpf(3)/4)*mp.gamma(mp.mpf(11)/4)/mp.gamma(3.5)) < 1e-7
print("M<|D|> =", mp.nstr(Dabs, 8), "  sqrt(y)<h> =", mp.nstr(h_half, 8), "  sqrt(y) M<h|D|> =", mp.nstr(hD, 8))

# ---------------------------------------------------------------- 6. instanton dipole charge outside the core and its log
X = sp.symbols('x1:5', real=True); R2 = sum(v**2 for v in X)
eta = sp.zeros(4); eta[0,1] = eta[2,3] = 1; eta[1,0] = eta[3,2] = -1
Apot = [sum(eta[m, n]*X[n] for n in range(4))/R2**2 for m in range(4)]
Fm = sp.Matrix(4, 4, lambda m, n: sp.diff(Apot[n], X[m]) - sp.diff(Apot[m], X[n]))
pt = dict(zip(X, [sp.Rational(1,2), sp.Rational(-3,4), 1, sp.Rational(5,4)])); Fn = Fm.subs(pt)
dens = (Fn[0,1]*Fn[2,3] - Fn[0,2]*Fn[1,3] + Fn[0,3]*Fn[1,2])*4/(16*sp.pi**2)  # (1/16 pi^2) F.Fdual
ratio = sp.nsimplify(sp.simplify(dens*sp.pi**2*R2.subs(pt)**4))
assert abs(ratio) == 1                                  # sign is the orientation of the chosen eta symbol
e = mp.mpf('1e-6')                                     # FT of x^-8 in d=4: coefficient of q^4 log q^2
ft = lambda s, q: mp.pi**2*mp.mpf(2)**(4-2*s)*mp.gamma(2-s)/mp.gamma(s)*mp.mpf(q)**(2*s-4)
c = (ft(4+e, mp.e) / mp.e**4 - ft(4+e, 1))/2           # log q^2 = 2 at q=e
assert abs(c/mp.pi**2 + mp.mpf(1)/192) < 1e-5
print("all checks passed")
