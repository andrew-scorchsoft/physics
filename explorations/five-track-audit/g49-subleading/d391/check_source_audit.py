"""D391 source audit. Independent checks of the doubled RR source algebra (MZ App. D), the nonlinear source shift,
the null lift, special-versus-ordinary sources, Agmon's dilaton disks, and the averaged dilaton reduction.
Forms are real Koszul matrices: d = p wedge, d^T = contraction, so d d^T + d^T d = p^2."""
from itertools import combinations
import numpy as np, sympy as sp, mpmath as mp
from scipy.optimize import root
rng = np.random.default_rng(391)


def wedge(p, k):
    n = len(p); A = list(combinations(range(n), k)); B = list(combinations(range(n), k+1))
    M = np.zeros((len(B), len(A)))
    for j, a in enumerate(A):
        for m in range(n):
            if m not in a:
                M[B.index(tuple(sorted(a+(m,)))), j] += (-1)**sum(x < m for x in a)*p[m]
    return M


# --- 1. MZ (D.6), (D.14), (D.17), (D.18) ------------------------------------------------------------
def stat(H, b, *homog):
    """Stationary value of x.H.x/2 + b.x for consistent sources."""
    x = -np.linalg.pinv(H) @ b
    assert np.allclose(H @ x + b, 0)
    return b @ x/2, x


def doubled(p, A=None):
    """Hessian in (P, R, Q), with an optional ordinary quadratic Gamma = Q.A.Q/2."""
    d0, d1 = wedge(p, 0), wedge(p, 1); n = len(p); r = d1.shape[0]
    H = np.zeros((1+r+n,)*2); q = slice(1+r, None); R = slice(1, 1+r)
    H[:1, :1] = d0.T @ d0; H[R, R] = -d1 @ d1.T
    H[q, :1] = -d0; H[:1, q] = -d0.T; H[q, R] = -d1.T; H[R, q] = -d1
    if A is not None: H[q, q] = A
    return H, d0, d1


p2 = np.array([1., 2.]); J = np.array([3., 4.]); j = np.array([6.])
H, d0, d1 = doubled(p2)
S, _ = stat(H, np.concatenate([j, [0], J]))
pole = lambda c, j, D: (c+j/2)@(c+j/2)/D - j@j/(4*D)
c = d0.T @ J
assert np.isclose(S, 24.9) and np.isclose(S, pole(c, j, 5)-J@J/2)
assert np.isclose(pole(c, j, 5)+J@J/2, 49.9)                       # (D.18) as printed
S0, _ = stat(H, np.concatenate([j, [0], 0*J])); assert np.isclose(S0, 0)      # pure j^2 cancels
p = rng.normal(size=4); H, d0, d1 = doubled(p); D = p@p; n = 4
J, e = rng.normal(size=4), rng.normal(size=4); j = rng.normal(size=1); K = d1 @ e
S, _ = stat(H, np.concatenate([j, K, J])); jt = j-d0.T@e; c = d0.T@J
assert np.isclose(S, pole(c, jt, D)-J@J/2+J@e)                     # includes the closed rank-two source
# and with J+~ = e, J-~ = m (j = d^T m): the corrected (D.18), term by term
m = d0 @ j/D; a = J-(e-m)/2
assert np.isclose(S, (d0.T@a)@(d0.T@a)/D - (d0.T@(e-m))@(d0.T@(e-m))/(4*D) - J@J/2 + J@e)

# --- 2. nonlinear Gamma[Q,Phi], field-dependent j(Phi), K(Phi) --------------------------------------
PL, PT = d0@d0.T/D, d1.T@d1/D
T3 = rng.normal(size=(4, 4, 4))*.05; w = rng.normal(size=4)
A = rng.normal(size=(4, 4))*.1; A = A+A.T
Gam = lambda Q, f: np.einsum('abc,a,b,c', T3, Q, Q, Q)+Q@A@Q*(1+f)/2+f*w@Q
dGam = lambda Q, f: (np.einsum('abc,b,c->a', T3, Q, Q)+np.einsum('abc,a,c->b', T3, Q, Q)
                     + np.einsum('abc,a,b->c', T3, Q, Q)+(1+f)*A@Q+f*w)
jf = lambda f: np.array([.7+f*f]); Kf = lambda f: d1@e*(1-f)
for f in (.3, -.8):
    shift = d0@jf(f)/D + d1.T@Kf(f)/D
    q = root(lambda v: v-(PL-PT)@dGam(v+shift, f), np.zeros(4), tol=1e-13).x        # saddle of the reduced action
    Q = q+shift; g = dGam(Q, f); assert np.allclose(q, (PL-PT)@g)
    red = -q@(PL-PT)@q/2+Gam(Q, f)
    P, R = d0.T@g/D, d1@g/D                                        # full saddle
    assert np.allclose(d0.T@d0@P-d0.T@Q+jf(f), 0) and np.allclose(-d1@d1.T@R-d1@Q+Kf(f), 0)
    assert np.allclose(d0@P+d1.T@R, g)
    full = (d0@P)@(d0@P)/2-(d1.T@R)@(d1.T@R)/2-Q@(d0@P+d1.T@R)+Gam(Q, f)+P@jf(f)+R@Kf(f)
    assert np.isclose(full, red)                                   # no j^2 or K^2 left over

# --- 2b. MSV-literal source (constant j0, moving part M in Gamma) against j(Phi) = j0 + d^T M ---------
j0, M = rng.normal(size=1), rng.normal(size=4)
SA, _ = stat(H, np.concatenate([j0+d0.T@M, 0*K, J]))               # promoted special source, ordinary J
SB, _ = stat(H, np.concatenate([j0, 0*K, J+M/2]))                  # MSV: same total response
s = j0+d0.T@M
assert np.allclose(s+2*d0.T@J, j0+2*d0.T@(J+M/2))                  # equal amputated response
assert np.isclose(SB-SA, (s@s-j0@j0)/(4*D)-M@M/8-J@M/2)            # but a different exchange and contact

# --- 3. null lift, LSZ weight, kernel identity ------------------------------------------------------
eta = np.diag([-1., 1, 1, 1, 1]); k = np.array([3., 0, 0, 0, 3]); l = rng.normal(size=5)
pu, kn = k, k@eta; nl = l@eta                                       # lower-index p and n
for eps in (1, 1e-6):
    pl, pup = eps*kn, eps*k
    R0 = -.5*(np.outer(pl, nl)-np.outer(nl, pl))/(pup@nl)
    assert np.allclose(pup@R0, .5*pl)                               # p^mu R = p/2, i.e. d^+R0 = -dP0
    assert np.isclose(abs(R0).max(), abs(-.5*(np.outer(kn, nl)-np.outer(nl, kn))/(k@nl)).max())
n2 = rng.normal(size=5)@eta
assert not np.allclose(R0, -.5*(np.outer(kn, n2)-np.outer(n2, kn))/(k@n2))        # reference and ray dependent
# D3 flux: rank-two parallel source at transverse momentum is conserved but not closed, so it is P_-^(2), never K
pt = np.array([0, 0, 0, 0, 1.3, .4]); F2 = np.zeros(15); ix = list(combinations(range(6), 2))
for v, t in zip(rng.normal(size=6), combinations(range(4), 2)): F2[ix.index(t)] = v
assert np.allclose(wedge(pt, 1).T@F2, 0) and np.linalg.norm(wedge(pt, 2)@F2) > .1

# --- 4. Agmon (2.57), (2.65), (6.6)-(6.10), (6.12) ---------------------------------------------------
I = lambda z: z*mp.quad(lambda y: ((1+y*y)*(1-y)**(z-1)/(1+y)**(z+1)-1)/y, [0, .5, 1])   # log(eps) dropped, O(z)
for z in (mp.mpf('.5'), mp.mpf(1)):                                 # (2.68) holds, so I -> 1 when z -> 0
    assert abs(I(z)-1+z*(mp.digamma(1+z/2)+mp.euler+mp.log(4))) < 1e-7
z = mp.mpf('.7'); assert abs(z*mp.quad(lambda u: u**(z-1), [0, 1])-1) < 1e-8                 # the +1 of (2.65)
kap, y, x, g, C = sp.symbols('kappa y x g C', positive=True); al2 = sp.symbols('alpha2', positive=True)
rep = {g: 4*sp.pi**sp.Rational(5, 2)*al2/y, C: 4*sp.pi**3*y}; k2 = (2*sp.pi)**7*al2**2/(2*y**2)
assert sp.simplify((g**2*C).subs(rep)-sp.pi*k2*y) == 0
assert sp.simplify(((sp.sqrt(2)*g*C/sp.pi)**2).subs(rep)-(2*sp.sqrt(2)*sp.pi*y)**2*k2) == 0
a = sp.pi*kap**2*y; exch = sp.Integer(8)*a/2                       # (2 sqrt2 gC)^2/(2C)
dd = -8*a+exch; act = 2*sp.pi*sp.I*(x+sp.I*y)
Dy = lambda f: y*sp.diff(f, y)
assert exch == 4*a and sp.simplify(dd-2*kap**2*Dy(Dy(act))) == 0 and sp.simplify(-8*a-2*kap**2*Dy(Dy(act))) != 0
Haa = lambda f: y**2*sp.diff(f, x, 2)-y*sp.diff(f, y); Hda = lambda f: y**2*sp.diff(f, x, y)+y*sp.diff(f, x)
aa, ad = 2*kap**2*Haa(act), -2*kap**2*Hda(act)
assert sp.simplify(aa-4*a) == 0 and sp.simplify(ad+4*sp.I*a) == 0 and sp.simplify((aa+2*sp.I*ad-dd)/2-8*a) == 0
assert sp.simplify((4*a+2*sp.I*(-4*sp.I*a)+8*a)/2-10*a) == 0         # (2.66) needs -i in (2.62); gives the naive 5
# reference terms: sum over pairs of (l_i.p_j + l_j.p_i) = -N, so (2.80) is N/sqrt2 = sqrt8 at N=4
N = 4; lam = -N; assert np.isclose(-lam/np.sqrt(2), np.sqrt(8)) and -np.sqrt(2)*np.sqrt(8) != lam/2

# --- 5. averaged reduction, R_d and C_d -------------------------------------------------------------
F = sp.Function('F')(x, y); Ad, Add, Aad, Ada = sp.symbols('A_d A_dd A_ad A_da')
U = lambda f: y*sp.diff(f, x)+sp.I*y*sp.diff(f, y); V = lambda f: y*sp.diff(f, x)-sp.I*y*sp.diff(f, y)
Lap = y**2*(sp.diff(F, x, 2)+sp.diff(F, y, 2))
assert sp.simplify(U(V(F))-sp.I*V(F)-Lap) == 0 and sp.simplify(V(U(F))+sp.I*U(F)-Lap) == 0
Aaa = y**2*sp.diff(F, x, 2)-Ad
G1, G2 = Aaa+Add+sp.I*(Ada-Aad), Aaa+Add-sp.I*(Ada-Aad)
assert sp.simplify((G1+G2)/2-Lap-(Add-Ad-y**2*sp.diff(F, y, 2))) == 0
f = sp.Function('f')(y); Q = sp.exp(-2*sp.pi*y); t = -2*sp.pi*y; FF = Q*f
Rd = Ad-t*FF; Cd = Add-(t**2+t)*FF-2*t*Rd
assert sp.simplify(Add-Ad-Dy(Dy(FF))+Dy(FF)-(2*t*(Rd-Q*Dy(f))+Cd-Rd-Q*(Dy(Dy(f))-Dy(f)))) == 0
# target grade: with r=[Q y^-1/2]R_d, C=[Q y^1/2](C_d-R_d), E=-4pi r-2pi c+C; E=-2pi c leaves C=4pi r, no c
c_, r_, C_ = sp.symbols('c r C_'); fs = 1+c_/sp.sqrt(y)
E = sp.expand((2*t*(r_/sp.sqrt(y)-Dy(fs))+C_*sp.sqrt(y)-(Dy(Dy(fs))-Dy(fs)))/sp.sqrt(y)).subs(y, sp.oo)
assert sp.simplify(E-(-4*sp.pi*r_-2*sp.pi*c_+C_)) == 0 and sp.solve(sp.Eq(E, -2*sp.pi*c_), C_) == [4*sp.pi*r_]

# --- 6. DUAL-CUT: erfc ratio at the saddle, by quadrature -------------------------------------------
for yy in (1, 3):
    Kq = lambda u: mp.sqrt(yy/(2*mp.pi*u))*mp.exp(-yy*(2*mp.pi**2*u+1/(2*u)-2*mp.pi))/u
    uc = 1/(2*mp.pi); lo, hi = mp.quad(Kq, [0, uc/4, uc]), mp.quad(Kq, [uc, 4*uc, 40*uc])
    assert abs(hi/(lo+hi)-(1-mp.exp(4*mp.pi*yy)*mp.erfc(2*mp.sqrt(mp.pi*yy)))/2) < 1e-8
# closed scalar fusion: string-frame screen gives F_1 = -2a dC0
a_, pk = 1., 2.; ps = np.array([1., 0, 0, 1, 0]); ks = np.array([-1., 0, 0, 1, 0]); pk = ps@eta@ks
pl, kl = ps@eta, ks@eta; ll = kl/pk; h = a_*(eta-np.outer(pl, ll)-np.outer(ll, pl))
tr = np.trace(eta@h)+5*a_                                           # five spectator directions of the ten
HQ = h@eta@kl/2-tr*kl/4; q1 = 2*(pl+kl)*((ps+ks)@HQ)/(2*pk)-HQ
assert np.isclose(tr, 8) and np.allclose(HQ, -2*kl) and np.allclose((q1+HQ)/2, -(pl+kl))
print('all D391 source-audit checks passed')
