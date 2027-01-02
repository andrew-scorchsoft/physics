#!/usr/bin/env python3
"""Controls for NEUTRAL-LOGS.md. Exact sympy plus small numerical checks; a few seconds.

Units: M^2 = sqrt(y)/alpha' = 1, T3 = (2 pi)^-3, 2 kappa^2 = (2 pi)^7, L^4 = 4 pi (one brane).
Every 'log' is the coefficient of log(Lambda^2/(-s)), i.e. of log(1/(alpha' p^2)) in string units.
These checks test arithmetic. They do not prove the string cut-off or modular statements.
"""
from itertools import permutations
import numpy as np
import sympy as sp

pi, y = sp.pi, sp.symbols('y', positive=True)
T = 1/(2*pi)**3
k2 = (2*pi)**7/2                       # kappa^2
L4 = 4*pi
assert sp.simplify(2*k2*T**2 - 2*pi) == 0          # Dirac/BPS relation for one D3
assert sp.simplify(k2*T - 2*pi**3*L4) == 0         # 2 kappa^2 T = 4 pi^3 L^4 (6D Green function)

# disk values (D425 REFERENCE.md)
F_D, f1_D, ER_D = 2*pi**5*y/3, sp.zeta(2)*y, pi*y/6

# ---------------------------------------------------------------- 0. DBI and t8 normalisation
eta = np.diag([-1., 1, 1, 1])
def field(k, e): return np.outer(k, e) - np.outer(e, k)      # F_{mu nu}/i, indices down
def tr(*Fs):
    m = np.eye(4, dtype=complex)
    for f in Fs: m = m @ eta @ f
    return np.trace(m)
def quartic(Fs):                        # multilinear part of trF^4 - (trF^2)^2/4
    return sum(tr(*(Fs[i] for i in p))
               - tr(Fs[p[0]], Fs[p[1]])*tr(Fs[p[2]], Fs[p[3]])/4 for p in permutations(range(4)))
eps4 = np.zeros((4,)*4)
for p in permutations(range(4)): eps4[p] = np.linalg.det(np.eye(4)[list(p)])
def dual_sign(f):
    up = eta @ f @ eta
    return np.real(np.einsum('abcd,cd->ab', eps4, up)[0, 1:]@f[0, 1:].conj()
                   / (2j*(f[0, 1:]@f[0, 1:].conj())))
E, th = 0.83, 0.71
def leg(nx, sgn, hel):
    n = np.array([np.sin(nx), 0, np.cos(nx)])
    a = np.array([np.cos(nx), 0, -np.sin(nx)]); b = np.array([0, 1., 0])
    e = np.r_[0, a + 1j*hel*b]/np.sqrt(2)
    k = sgn*E*np.r_[-1, n]
    f = field(k, e); return f, round(dual_sign(f))
legs = [(0., 1), (np.pi, 1), (th, -1), (th+np.pi, -1)]
def pick(d): return [next(f for f, s in (leg(a, g, h) for h in (1, -1)) if s == want)
                     for (a, g), want in zip(legs, d)]
s = 4*E**2; t = -s*(1-np.cos(th))/2; u = -s-t
for duals, X in (((1, 1, -1, -1), s*s), ((1, -1, 1, -1), t*t), ((1, -1, -1, 1), u*u)):
    q = quartic(pick(duals))
    assert abs(abs(q/8) - X/2) < 1e-10          # DBI tree = X/(2T), not X/T
    # t8 F^4 = 24[trF^4-(trF^2)^2/4]; K = t8 (ke)^4 = t8 F1F2F3F4/16
    K = 24*(q/24)/16
    assert abs(abs(K) - X/4) < 1e-10
assert abs(quartic(pick((1, 1, 1, -1)))) < 1e-10 and abs(quartic(pick((1, 1, 1, 1)))) < 1e-10
K_over_X = sp.Rational(1, 4)
# disk leading term of SWY (5.3), 2^5 pi K (pi^2/2), is the DBI tree
assert sp.simplify(32*pi*pi**2/2*K_over_X - 1/(2*T)) == 0
assert sp.simplify(32*pi*pi**4*y/48 - F_D) == 0

# ---------------------------------------------------------------- 1. open loop
bubble = 1/(16*pi**2)                   # log coefficient of the scalar bubble
half = sp.Rational(1, 2)                # identical two-particle multiplet states
F_open = sp.simplify(half*(1/(2*T))**2*bubble/K_over_X)
assert F_open == 2*pi**4
# Watson: tree(bulk->2 open) * (1/2)*tree4*bubble ; s^2 = 4 t_E^2
f1_open = sp.simplify(half*(1/(2*T))*bubble*4)
assert f1_open == pi/2
# curvature: L = c/(32 pi^2) W^2 log, disk L = E_R/(64 pi^2) C_R, W^2 = C_R on tangent shear
c = 6*sp.Rational(1, 120) + 4*sp.Rational(1, 40) + sp.Rational(1, 10)
assert c == sp.Rational(1, 4)
Riem2, Ric2 = 1, sp.Rational(1, 4)
assert Riem2 - 2*Ric2 == half
assert sp.simplify(T*pi/8 - 1/(64*pi**2)) == 0
ER_open = sp.simplify(c/(32*pi**2)*64*pi**2)
assert ER_open == half
# second method: direct two-particle cuts of a unit shear graviton, in units kappa^2 s^2
x, w = np.polynomial.legendre.leggauss(12); ph = 2*np.pi*np.arange(16)/16
acc = np.zeros(3); pol = np.zeros((3, 3)); pol[0, 1] = pol[1, 0] = 1/np.sqrt(2)
for cx, wx in zip(x, w):
    for p in ph:
        sx = np.sqrt(1-cx*cx); n = np.array([sx*np.cos(p), sx*np.sin(p), cx])
        a = np.array([cx*np.cos(p), cx*np.sin(p), -sx]); b = np.cross(n, a); m = a+1j*b
        sc = 2*np.outer(n, n)/4                                  # d phi d phi, |k|^2 = s/4
        fe = np.sqrt(1)*(np.outer(m, n)+np.outer(n, m))/4        # Weyl pair
        ph_ = np.outer(m, m)/2                                   # opposite-helicity photons
        acc += wx/2/16*np.array([abs((pol*z).sum())**2 for z in (sc, fe, ph_)])
acc *= np.array([1, 2, 2])              # two orderings for distinct pairs, then common 1/2
assert np.allclose(acc, [1/30, 1/10, 2/5])
tot = 6*acc[0]+4*acc[1]+acc[2]; assert abs(tot-1) < 1e-12
# (the dilaton partner gives the same total: two helicity channels, each |kappa s/sqrt2|^2)
# amplitude = kappa^2 s^2 * (1/2)*bubble*log must equal E_R kappa^2 s^2/(16 pi^2)
assert sp.simplify(half*bubble*16*pi**2 - ER_open) == 0

r_open = [sp.simplify(a/b) for a, b in ((F_open, F_D), (f1_open, f1_D), (ER_open, ER_D))]
assert all(sp.simplify(r - 3/(pi*y)) == 0 for r in r_open)

# ---------------------------------------------------------------- 2. bulk exchange between two disks
I6 = pi**3/(2*pi)**6/2                  # int d^6q/(2pi)^6 q^-6 -> I6 log Lambda^2
assert sp.simplify(I6 - 1/(128*pi**3)) == 0
S, kk, q, g = sp.symbols('S kk q g', positive=True)   # s, external k_perp^2, |q|, 1/q
Cn = sp.symbols('Cn')
def avg(expr):                          # average over S^5 of (qhat.k)^n, n<=4
    e = sp.expand(expr)
    return sp.expand(sum(e.coeff(Cn, n)*v for n, v in
                         ((0, 1), (2, kk/6), (4, 3*kk**2/48))))
def logcoef(f):                         # coefficient of q^-6 at large q
    ser = sp.series(f, g, 0, 7).removeO()
    return sp.simplify(avg(sp.expand(ser).coeff(g, 6)))
P = lambda m: g**2/(1 - m*g**2)         # 1/(q^2-m)
Pk = g**2/(1 - 2*Cn*g + kk*g**2)        # 1/(q-k)^2
assert logcoef(P(S)) == S**2
assert sp.simplify(logcoef(P(S)*Pk) - (S - kk/3)) == 0
assert sp.simplify(logcoef(g**2*Pk) + kk/3) == 0
assert logcoef(P(S)*Pk*Pk) == 1
# F: vertices kappa/sqrt2 <12>^2, dilaton + axion
F_bulk = sp.simplify(k2*I6/K_over_X)
assert F_bulk == 2*pi**4
# f1, diagram A: bulk scalar scatters on brane (s L^4 4 pi^3/q^2), then makes two photons
on = lambda e: sp.simplify(e.subs(kk, S)/S)
f1_A = sp.simplify(4*pi**3*L4*on(logcoef(P(S)*Pk))*I6*4)
# diagram B: each photon mixes with B2/C2, bulk phi H H vertex: -2 k2 T k^2 int 1/(q1^2 q2^2)
f1_B = sp.simplify(-2*k2*T*on(logcoef(g**2*Pk))*I6*4)
assert f1_A == pi/3 and f1_B == pi/6
# its numerator: H1.H2 = -3 q1.q2 F1.F2 for two photons of the same duality (d -> i p, b = F)
rng = np.random.default_rng(1); F1, F2 = pick((1, 1, -1, -1))[:2]
q1, q2 = rng.normal(size=6), rng.normal(size=6); G = np.diag([-1.]+[1.]*9)
def H(F, k4, q):
    B = np.zeros((10, 10), complex); B[:4, :4] = F
    A = np.einsum('m,np->mnp', np.r_[k4, q], B)
    return A + A.transpose(2, 0, 1) + A.transpose(1, 2, 0)
Ha, Hb = H(F1, E*np.array([-1, 0, 0, 1.]), q1), H(F2, E*np.array([-1, 0, 0, -1.]), q2)
HH = -np.einsum('abc,def,ad,be,cf->', Ha, Hb, G, G, G)
FF = np.einsum('ab,cd,ac,bd->', F1, F2, eta, eta)
assert abs(FF) > .1 and abs(HH + 3*(q1@q2)*FF) < 1e-9
# curvature: second Born term in the 1/r^4 background
ER_bulk = sp.simplify((4*pi**3*L4)**2*I6/(k2/(16*pi**2)))
assert ER_bulk == half
# check of diagram A against Gubser-Hashimoto hep-th/9805140 table 1, b_{1,1}
for l, b11 in ((0, -sp.Rational(1, 6)), (1, -sp.Rational(1, 24)), (2, -sp.Rational(1, 60))):
    nu = l+2
    born = pi/2*sp.gamma(3)*sp.gamma(nu-1)/(8*sp.gamma(2)**2*sp.gamma(nu+2))
    assert sp.simplify(-2*2*2*born/pi - b11) == 0    # two equal halves (r -> R^2/r), log w^2
born0 = pi/48*L4                         # phase shift, coefficient of s^2
assert sp.simplify(born0/pi*4 - f1_A) == 0

# ---------------------------------------------------------------- 3. totals and log y
tot3 = (F_open+F_bulk, f1_open+f1_A+f1_B, ER_open+ER_bulk)
assert [sp.simplify(z) for z in tot3] == [4*pi**4, pi, 1]
for z, d in zip(tot3, (F_D, f1_D, ER_D)):
    assert sp.simplify(z/d - 6/(pi*y)) == 0
    assert sp.simplify(z*(-half)/d*ER_D + half) == 0       # alpha' s = sqrt(y) s/M^2
# compact transverse circle: cut-off M_w^2 = (R/alpha')^2, so p^2/M_w^2 ~ y; open loop alone
for z, d in zip((F_open, f1_open, ER_open), (F_D, f1_D, ER_D)):
    assert sp.simplify(z*(-1)/d*ER_D + half) == 0
# BBG (4.12),(4.14): tree zeta(2) y/(64 pi^3 V); loop after Poisson (1/128 pi^2 V) int dt/t
assert sp.simplify((1/(128*pi**2))/(sp.zeta(2)*y/(64*pi**3)) - ER_open/ER_D) == 0
print('open loop  F,f1,E_R =', F_open, f1_open, ER_open)
print('bulk       F,f1,E_R =', F_bulk, f'{f1_A}+{f1_B}', ER_bulk)
print('ratio to disk: open 3/(pi y), total 6/(pi y); all assertions passed')
