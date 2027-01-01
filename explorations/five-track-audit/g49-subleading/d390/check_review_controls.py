"""Hostile review of CONTROLS-ROUTE: own enumeration and rows, theta-dressed photon legs, fixed-separation slopes,
W^2 disc with both changers on the w legs, RR disc, LSWY charge-one equation, SWY normalisation."""
import itertools
import mpmath as mp
import numpy as np
import sympy as sp

H, G = sp.Rational, sp.gamma

# ---------------------------------------------------------------- 1. enumeration by power count and symmetry
# A surface with Euler number X, j photons, light legs: P = X - j/2 - d/4. Each vertex replaces j leading W^2F discs (P=0).
# Scaling in the leading integral: w~r^(1/2), chi~r^(-1/2), lambda~r^(-3/4), mu~r^(1/4), xi1~r. One photon carries cos(angle).
found = {}
for X, j, nw, nc, nm, nl, nx in itertools.product((1, 0, -1), range(4), range(7), range(7), range(5), range(5), range(3)):
    d = H(nw+nc+2*nx)+H(3, 2)*(nm+nl)
    if H(X)-H(j, 2)-d/4 != -H(1, 2):
        continue
    if (nw+nm) % 2 or (nw+nl) % 2 or (nm-nl+2*nc) % 4:        # boundary changers in pairs, dotted spin integer, SU(4) centre
        continue
    if nw+nm == 0 and (X == 1 or (j and nc == 0 and nl == 0 and nx == 0)):
        continue                                             # no D3 edge (pure D(-1) disc is shift invariant) / lone triplet F
    if j >= 1 and nw+nl == 0:
        continue                                             # a dotted triplet needs a dotted partner (chi mu mu F)
    p = H(nw, 2)-H(nc, 2)-H(3*nl, 4)+H(nm, 4)+nx
    key = {(0, 1): 'A', (0, 3): 'B', (1, 2): 'C', (1, 0): 'D', (2, 1): 'E', (0, -1): 'F'}.get((j, p))
    assert key, (X, j, nw, nc, nm, nl, nx, p)
    found.setdefault(key, []).append((X, j, nw, nc, nm, nl, nx))
assert set(found) == set('ABCDEF') and not any(v[1] == 3 for vs in found.values() for v in vs)
for k_, v_ in sorted(found.items()):
    print('   ', k_, v_)
print("1 half-order vertices (X,j,w,chi,mu,lam,xi1):", {k: len(v) for k, v in sorted(found.items())}, "- nothing outside A-F")

# fermion contractions that matter, from the actual 16x16 quadratic form: <mu lam> ~ 1/w without chi, <lam lam> ~ chi/w^2, <mu mu>=0
rng = np.random.default_rng(3)
sig = [np.array(m, complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
def sigma6(v):                                               # antisymmetric 4x4, S^dag S = v^2
    a, b, c = v[0]+1j*v[1], v[2]+1j*v[3], v[4]+1j*v[5]
    return np.array([[0, a, b, c], [-a, 0, c.conj(), -b.conj()], [-b, -c.conj(), 0, a.conj()], [-c, b.conj(), -a.conj(), 0]])
def prop(w, chi):
    """order mub(4) mu(4) lam(2x4); S = mub X mu + mub w lam + mu wb lam."""
    M = np.zeros((16, 16), complex)
    M[:4, 4:8] = sigma6(chi)
    for a in range(2):
        M[:4, 8+4*a:12+4*a] = w[a]*np.eye(4)
        M[4:8, 8+4*a:12+4*a] = (np.array([[0, 1], [-1, 0]])@w.conj())[a]*np.eye(4)
    return np.linalg.inv(M-M.T)
w = rng.normal(size=2)+1j*rng.normal(size=2); chi = rng.normal(size=6)
g1, g2, g3 = prop(w, chi), prop(w, 2*chi), prop(2*w, chi)
assert np.allclose(g1[:8, :8], 0) and np.allclose(g1[:8, 8:], g2[:8, 8:]) and np.allclose(g3[:8, 8:], g1[:8, 8:]/2)
assert np.allclose(g2[8:, 8:], 2*g1[8:, 8:]) and np.allclose(g3[8:, 8:], g1[8:, 8:]/4)
# mub w F lam: proportional to F.W/|W| only
W = np.array([w.conj()@s@w for s in sig]).real
f0 = rng.normal(size=3); Fm = sum(f*s for f, s in zip(f0, sig))
v = w@Fm.T                                                    # either index order differs by the sign of sigma_2 only
ins = lambda F: sum((w@F)[a]*g1[A, 8+4*a+A] for a in range(2) for A in range(4))
vec = np.array([ins(s) for s in sig]); vec2 = np.array([ins(s.T) for s in sig])
par = lambda u: np.linalg.norm(np.cross(u, W)) < 1e-10*np.linalg.norm(u)*np.linalg.norm(W)
assert par(vec) or par(vec2), (vec, vec2, W)

# rows by brute three-dimensional quadrature of SWY's reduced integral, d^3W e^{-r^2+J.W}; coefficient of J^{2n}
mn = lambda n: G(n+2)/G(n+H(3, 2))
xs, wx = np.polynomial.legendre.leggauss(60)
rs, wr = .5*9*(xs+1), .5*9*wx
terms = {'A': lambda r, z: (r, 1, 0), 'B': lambda r, z: (r**3, 1, 0), 'F': lambda r, z: (1/r, 1, 0),
         'C': lambda r, z: (r, 1, 1), 'D': lambda r, z: (1/r, 1, 1), 'E': lambda r, z: (r, 1, 2)}
names = 'ABCDEF'
sA = dict(zip(names, [sp.Symbol(s_) for s_ in names]))
n = sp.symbols('n')
Y = (sA['A'] + (n+2)*sA['B'] + 2*n*sA['C'] + (2*n*sA['D']+2*n*(2*n+1)*sA['E']+sA['F'])/(n+1))
from math import factorial as fac
for k in range(3):
    def I(rad, up):                                          # up: 0 plain, 1 extra z, 2 extra J^2 (J=1 unit vector)
        m = 2*k-up
        if m < 0:
            return 0.
        zpow = (rs[:, None]*xs[None, :])**(m+(1 if up == 1 else 0))/fac(m)
        return (wr[:, None]*wx[None, :]*rs[:, None]**2*np.exp(-rs[:, None]**2)*rad(rs)[:, None]*zpow).sum()
    lead = I(lambda r: 1+0*r, 0)*float(mn(k))
    rad = {'A': (lambda r: r, 0), 'B': (lambda r: r**3, 0), 'F': (lambda r: 1/r, 0), 'C': (lambda r: r, 1), 'D': (lambda r: 1/r, 1), 'E': (lambda r: r, 2)}
    for nm, (fr, up) in rad.items():
        got = I(fr, up)/lead
        assert abs(got-float(sp.diff(Y, sA[nm]).subs(n, k))) < 1e-9, (nm, k, got)
y = lambda k: sp.expand(Y.subs(n, k))
L = sA['F']-2*sA['D']+2*sA['E']
p2 = sA['B']+2*sA['C']+4*sA['E']
assert sp.expand(3*(y(2)-2*y(1)+y(0))-L) == 0 and sp.expand(3*y(2)-4*y(1)+y(0)-2*p2) == 0
print("  rows y_n for n=0,1,2, L and p2: confirmed by direct quadrature")

# ---------------------------------------------------------------- 2. theta-dressed photon legs: the claim 'd_F cancels' is incomplete
cB, cT, d, dp, e1, e2, r0, r1, cBp, cTp = sp.symbols('c_B c_T d dprime eps1 eps2 rho0 rho1 cBp cTp')
# A top photon (theta^4) minus a bottom photon: z(d r + d'/r); pair term r j^2 minus its bottom-bottom value: eps1 (mixed), eps2 (top-top).
pairE = {k: sp.diff(y(k), sA['E'])/(k*(2*k-1)) for k in (1, 2)}  # per photon pair
assert pairE == {1: 3, 2: H(10, 9)}
R2 = y(0)+cB+cT+cBp+cTp
RF_top = y(1)+cB+2*d+(cBp+2*dp)/2+pairE[1]*e2                # bottom scalar, two top photons
RF_bot = y(1)+cT+cTp/2                                       # top scalar, two bottom photons
F4 = y(2)+2*d+2*dp/3+pairE[2]*(4*e1+e2)
ward = sp.solve(RF_top-RF_bot, cT)[0]                        # the two readings of D2RF2 agree
I_th = -dp+H(40, 3)*e1-H(17, 3)*e2
pure = {cBp: 0, cTp: 0}                                      # pure D(-1) disc: translation exact
assert sp.expand((3*F4-(L+6*RF_bot-3*R2+I_th)).subs(cT, ward).subs(pure)) == 0
assert sp.expand((3*F4-(2*p2+4*RF_bot-R2-2*cB+I_th)).subs(cT, ward).subs(pure)) == 0
# redefinition w->(1+beta F_top)w moves (C,D,E) legs by beta(-2,1,1): J.W shift beta r j_t.J gives 2 per top-top pair, 1 per mixed pair
be = sp.symbols('beta')
red = {d: -2*be, dp: be, e2: be, e1: be/2}
assert I_th.subs(red) == 0
assert sp.expand((3*F4).subs(pure).subs({cT: 0}).subs(red)-3*y(2)) == 0 and sp.expand((RF_top-y(1)-cB).subs(pure).subs(red)) == 0
# countermodel: polynomial vertices, all five controls pass, c_half != 0
cm = {**{s: 0 for s in sA.values()}, cB: 0, cBp: 0, cTp: 0, e1: 0, e2: 0, d: -dp/2}
vals = [sp.simplify(q.subs(cT, ward).subs(cm)) for q in (R2, RF_top, RF_bot, p2, L, cB, F4)]
assert vals[:6] == [0]*6 and vals[6] == -dp/3
print("2 3c/m2 = L+6rho1-3rho0 + I, I = -d'+(40/3)eps1-(17/3)eps2; polynomial countermodel passes all five controls with c_half/m2 =", vals[6])

# ---------------------------------------------------------------- 3. fixed separation: L and I are both slopes of the separated cylinder
# density at fixed chi^2=h after the eight lambda: W^(5+2n) e^{-hW}. Vertex h^q W^p (p-q=-1) on row n.
def slope(p, q, k, zpow=0, pair=False):                      # relative coefficient of h
    s = G(6+2*k+p)/G(6+2*k)
    return sp.simplify(s*(2*k if zpow else 1))
def rowval(q):                                               # chi Gaussian: h^q -> Gamma(3+q)/Gamma(3) / r^q
    return G(3+q)/G(3)
S = {}
for p, q in ((0, 1), (-1, 0), (1, 2)):                       # source-free and one-photon vertices (F and D types)
    for zp in ((0, 1) if q < 2 else (0,)):                   # a photon vertex with chi^4 would have weight 8, not 6
        Sl = [slope(p, q, k, zp) for k in range(3)]
        Lval = rowval(q)*(-2 if zp else 1)
        assert 3*(5*Sl[0]-7*Sl[1]+3*Sl[2]) == Lval, (p, q, zp, Sl)
        if zp:                                               # only the two top photons carry it
            dS = {k: Sl[k]/(2*k)*2 for k in (1, 2)}
            assert sp.simplify(9*dS[2]-H(21, 2)*dS[1]-(-rowval(q))) == 0
SE = [2*k*(2*k+1)*G(5+2*k)/G(6+2*k) for k in range(3)]       # W^2F^2
assert 3*(5*SE[0]-7*SE[1]+3*SE[2]) == 2
pr = {k: SE[k]/(k*(2*k-1)) for k in (1, 2)}
a1, a2 = H(-21, 2), 9
assert a2*pr[2]*4 == H(40, 3) and a1*pr[1]+a2*pr[2] == -H(17, 3)
print("3 L = 3(5S0-7S1+3S2) and I = 9(S2*-S2)-(21/2)(S1*-S1), * = two photons dressed by theta^4. So\n"
      "  3c/m2 = 15 S[R2] - (21/2)(S[RF2,top]+S[RF2,bottom]) + 9 S[D4F4 itself] + 6rho1 - 3rho0 (S in units 4pi^(3/2))")
# zero-flux annulus alone says nothing about D and E
assert slope(0, 1, 0, 1) == 0 and SE[0] == 0 and L.subs({sA['F']: 0, sA['E']: 0}) == -2*sA['D']
# exact cylinder: b^2 R(t,b) = sinh^2(a l)/l^2 + exponentially small, l=1/t: light strings with masses h+-J, no odd power
mp.mp.dps = 30
def b2R(t, a):
    r_, P = mp.e**(-2*mp.pi*t), mp.mpf(1)
    for k in range(1, int(75/(2*mp.pi*t))+2):
        x = r_**k; c = mp.cos(2*a)
        P *= (1-2*x*c+x*x)**2*(1+x)**4/((1+2*x*c+x*x)**2*(1-x)**4)
    return mp.tan(a)**2*P
for t in (mp.mpf('.08'), mp.mpf('.1')):
    for a in (mp.mpf('.1'), mp.mpf('.3')):
        rat = b2R(t, a)/(mp.sinh(a/t)**2*t**2)
        assert abs(rat-1) < 100*mp.e**(-mp.pi/t*(1-2*a/mp.pi)), (t, a, rat)
# D347 (1),(6): top = (pi J/b)^4 d_h^4 [1/(h^2-J^2)]/16: leading 15/2,105/2,189 and no relative h
h, J = sp.symbols('h J', positive=True)
top = sp.diff(1/(h**2-J**2), h, 4)/16
ser = sp.series(top, J, 0, 5).removeO()
assert [sp.simplify(ser.coeff(J, 2*k)*h**(6+2*k)) for k in range(3)] == [H(15, 2), H(105, 2), 189]
assert sp.series((sp.pi*J/sp.tan(sp.pi*J))**4, J, 0, 4).removeO().coeff(J, 1) == 0
# same top from the light integral: int W^(5+2n) e^{-hW}: (2n+5)!/(2n+1)!/16
assert [H(fac(2*k+5), 16*fac(2*k+1)) for k in range(3)] == [H(15, 2), H(105, 2), 189]
print("  exact cylinder kernel = sinh^2(aJ-type)/l^2 up to exp(-pi l): slopes S_n=0 given D347's translation Ward identity")

# ---------------------------------------------------------------- 4. c: NSNS with both changers on the w legs (a fourth chart), and the RR half
ph, Q = sp.symbols('phi Q', real=True)
z, v_ = sp.exp(sp.I*ph), sp.exp(-sp.I*ph)                     # w at 0, w+ at infinity, upper half plane branch
zh, vh = sp.exp(sp.I*ph/2), sp.exp(-sp.I*ph/2)
# tau_n(0)~ -(a'/2)p_n(z^-1/2+v^-1/2), tau_m(inf)~ +(a'/2)p_m(z^1/2+v^1/2), <tau tau>=(a'/2)/2 delta_mn; spin trace delta->4, pp->p^2; a'p^2=-Q
matter = sp.simplify(H(1, 2)*4 - (-Q)/2*(zh+vh)*(1/zh+1/vh))
assert sp.simplify(matter-2*(1+Q*(1+sp.cos(ph))/2)) == 0
nd = sp.simplify((zh/vh+vh/zh)/2)
assert sp.simplify(nd-sp.cos(ph)) == 0                       # DD fermion pair 1, ND pair cos(phi), reflection sign -1: 5-3cos for the trace
I0 = lambda p: mp.beta(p+mp.mpf(1)/2, mp.mpf(1)/2)           # int_0^pi sin^(2p)(phi/2)
Hq = lambda q: mp.gamma((1-q)/2)/(mp.sqrt(mp.pi)*mp.gamma(1-q/2))
for q in (mp.mpf('-2.6'), mp.mpf('-1.7'), mp.mpf('-4.1')):
    # ND minus DD: int [1+Q(1-x)] x^(-Q/2-1)/2 = 0
    assert abs((1+q)*I0(-q/2-1)-q*I0(-q/2)) < 1e-20
    f = lambda t: (1+q*(1+mp.cos(t))/2)*mp.sin(t/2)**(-q)/mp.sin(t)**2
    eps = mp.mpf('1e-3')                                     # finite part at the D(-1) end, symmetric cut
    fp = mp.quad(f, [0, .5, 1.5, 2.5, 3.1, mp.pi-eps])-1/eps
    assert abs(fp-mp.pi*q*Hq(q)/2) < 1e-2*abs(mp.pi*q*Hq(q)/2), (q, fp)   # pi Q H/2 per direction, 4 pi Q H for the trace
# RR: J_A=e^{-phi/2}S_A are fermionic currents. <S^dot(0) J_A(z) J_B(v) S_und(inf)>: dotted index at u gives u^-1/2, ghosts (zv)^-1/2, (z-v)^-1.
# Exchange antisymmetry with a symmetric p-slash gives u_z^-1/2 + u_v^-1/2 with v reached through the D(-1) arc: v^1/2 -> -exp(-i phi/2).
vc = -vh                                                      # continued root
assert sp.simplify(vc**2-v_) == 0 and sp.simplify(vc.subs(ph, sp.pi)-zh.subs(ph, sp.pi)) == 0    # continuous at the D(-1) arc
spin = 1/zh+1/vc                                             # dotted at z, or dotted at v
bos = 1/zh-1/vc                                              # Dirichlet image flips dX, same continued root
mixed = sp.simplify(spin*bos/(z-v_)*z*v_)
assert sp.simplify(mixed+1) == 0                              # constant: no endpoint singularity at either edge
pure = sp.simplify((z-v_)/(z*v_)/(z-v_)*z*v_)
assert pure == 1                                             # pure D(-1) reference: also constant
# wrong gluing (sum instead) has poles at the D3 edge
assert sp.limit(sp.simplify((1/zh+1/vh)**2*sp.sin(ph)), ph, 0) == 0 and sp.limit((1/zh+1/vh)**2/sp.sin(ph), ph, 0, '+') == sp.oo
# matter factors: 4 flavours p^2 a'/2 against 16 q^2 a'/2, both with 1/sqrt2 per fermion OPE: ratio p^2 H/(4 q^2)
ratio = H(4, 16)
# units: x = pi sqrt(a'/2) xt, labelled pair of exp(iqx) gives -q^2 pi^2 a'/2; mixed pair 1/C_D, C_D=pi^3/g; p^2=-Q/a'
gB, q2, ap, HQ = sp.symbols('g q2 alpha H_Q', positive=True)
rr = (-sp.pi**2*ap*q2/2)*ratio*(-Q/ap)/q2*HQ/(sp.pi**3/gB)
assert sp.simplify(rr-gB*Q*HQ/(8*sp.pi)) == 0
print("4 NSNS in the chart with both changers on w, w+: same integrand as chart A. RR: constant x sin^(-Q)(phi/2), value g Q H/(8 pi). c=0 twice")

# ---------------------------------------------------------------- 5. LSWY: any closed linear second-order system forbids a half order at charge one
yy, M2, k1 = sp.symbols('y lambda h1', positive=True)
cc = 2*sp.pi
a = sp.symbols('a0:5')
t = sp.symbols('t', positive=True)
def op(f):                                                   # e^{cy} y^2(d^2-c^2) e^{-cy} f
    return yy**2*(sp.diff(f, yy, 2)-2*cc*sp.diff(f, yy))
# integer-power source s0 + s1/y (any coupling to other integer-power rows, Jordan blocks included): half powers decouple and vanish
half = sum(a[i]*yy**(-H(2*i+1, 2)) for i in range(3))
eq = sp.expand((op(half)-M2*half).subs(yy, t**-2))
assert sp.simplify(eq.coeff(t, -1)-cc*a[0]) == 0 and not any(sp.expand(eq).coeff(t, 2*i) != 0 for i in range(-3, 4))
# supervertex degrees (graviton eta^4, tau 0, taubar 8, photons 0/4). Amplitude 16 is not MHV-like; the D-term starts at p^8
deg = {'R2': 8+0+4+4, 'D2RF2': 8+0+4+0+4, 'D4F4': 8+0+0+0+4+4}
assert set(deg.values()) == {16}
mom = {'R2': 4, 'D2RF2': 6, 'D4F4': 8}
assert [k for k in mom if mom[k] >= 8] == ['D4F4']
# a half power could only enter as (perturbative tau2^(3/2), first at D2R2 ~ p^6) x (charge-one vertex, first at R2 ~ p^4) / p^2
assert 6+4-2 > mom['D2RF2']
assert abs(mp.sqrt(200)*mp.besselk(1, 400)*mp.e**400*2/mp.sqrt(mp.pi/200)/mp.sqrt(200)-(1+mp.mpf(3)/3200)) < 1e-5
print("5 no half order in R2 or D2RF2 whatever the (integer-power) couplings in LSWY's equations; D4F4 alone admits the D-term")

# ---------------------------------------------------------------- 6. SWY's leading coefficient, radial scale and m2
ap, t2 = sp.symbols('alpha tau2', positive=True)
gs = 16*sp.pi**H(5, 2)*ap**2/t2
gym = (2*sp.pi)**-H(3, 2)/ap/sp.sqrt(t2)
pre = H(1, 576)*H(1, 2**24)*sp.pi**-17*gs**2*t2**-H(7, 2)*sp.pi**3*2**H(3, 2)*sp.pi**H(5, 2)*ap**-7*gym**-7*3*2**9
pre = sp.powsimp(sp.simplify(pre))
assert sp.simplify(pre/(H(96, 576)*sp.pi**4*ap**4/t2**2)) == 1           # SWY's 3*2^5/(4!)^2 pi^4 alpha'^4/tau2^2
assert sp.simplify(ap**2*gym**2/2-1/(16*sp.pi**3*t2)) == 0
W0 = sp.symbols('W', positive=True); A_ = ap**2*gym**2/2
assert sp.simplify(4*sp.pi**2/15*sp.integrate(W0**6*sp.exp(-W0**2), (W0, 0, sp.oo))*A_**-H(7, 2)-2**H(3, 2)*sp.pi**H(5, 2)*ap**-7*gym**-7) == 0
assert sp.simplify(mn(2)-16/(5*sp.sqrt(sp.pi))) == 0
print("6 4pi^4 normalisation chain, a=g/(16pi^3), m2=16/(5 sqrt pi): confirmed")
print("all checks passed")
