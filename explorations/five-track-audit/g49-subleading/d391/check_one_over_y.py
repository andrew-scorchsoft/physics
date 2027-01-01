"""Checks for D391 ONE-OVER-Y.md.  Run: python3 -B check_one_over_y.py  (about 10 s)
Units M0=1, b=beta*M0=2 pi y, p_+ = E+M0, U = h(x,theta) + f(x,theta)^2.
[exact] symbolic   [num] numerical   No check here tests the string vertices or the one-multiplet input.
"""
import itertools
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import quad
from scipy.linalg import expm
def ok(t, m): print(f"[{t}] {m}")
b, E, U, x, beta, y = sp.symbols('b E U x beta y', positive=True)

# 1. ---- dispersion law and theta normalisation from the 32x32 charges of the fluxed D4 --------------------
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kr(*a):
    m = np.eye(1)
    for t in a: m = np.kron(m, t)
    return m
G = [kr(*([sz]*k+[p]+[np.eye(2)]*(4-k))) for k in range(5) for p in (sx, sy)]
G11 = kr(*[sz]*5); g = [1j*G[0]]+G[1:]
def charges(ph1, ph2, P):
    a = (ph1*g[1]@g[2]+ph2*g[3]@g[4])@G11
    R = expm(-a/2)@(G11@g[0]@g[1]@g[2]@g[3]@g[4])@expm(a/2)
    w, v = np.linalg.eig(R); V = np.linalg.qr(v[:, np.isclose(w, 1)])[0]
    Z = V.conj().T@(g[0]@G11)@V; K = V.conj().T@sum(P[i]*g[0]@g[i+1] for i in range(4))@V
    return Z, K
rng = np.random.default_rng(1); hits = 0
for f in (0, .2, .7, -.5):
    P = rng.normal(size=4); ph = np.arctan(f); m = (1-f*f)/(1+f*f)
    for sg in (1, -1):
        Z, K = charges(ph, sg*ph, P); ev, W = np.linalg.eigh(Z)
        if f and not np.isclose(ev[0], -m): continue              # take the plane orientation with charge +1
        hits += 1; hi = W[:, 8:]                                              # eight kinematical charges
        assert np.allclose(hi.conj().T@K@hi, 0) and np.allclose(ev[8:], 1)   # {Q,Q}=E+M0 for every P and f
        e = np.linalg.eigvalsh(Z+K); EP = -e[0]
        assert np.allclose(e[:8], -EP)                             # eight null charges: short multiplet at every P
        assert np.isclose(P@P-EP**2+1-f*f*(EP+1)**2, 0)
assert hits >= 4
ok("num", "{Q,Q}=E+M0 for all P,f; shortness <=> P^2+M0^2-E^2 = f^2 (E+M0)^2 exactly (no f^4 term, no f^2P^2 term)")

# 2. ---- closed-string leg: D(-1) action in flux at fixed Einstein metric and fixed photon potential ----------
h, v = sp.symbols('h v')                                           # h: i dtau/(2y0)=h/(1+h); v=f^2 at base point
yr = 1/(1+h)                                                       # y/y0 when tau shifts at fixed taubar
lhs = h/(1+h) + yr*(yr*v)/(1+yr*v)                                 # [2 pi i tau + 4 pi y F2/(1+F2)]/(2b), F2=yr*v
assert sp.simplify(lhs-(h+v)/(1+h+v)) == 0
ok("exact", "axion-dilaton leg and photon pair enter only through U=h+f^2: 2 pi i tau' ... = -b(1-U)/(1+U)")

# 3. ---- covariant loop: t^2 p_+^4 (vertices) * p_+^-4 (theta^8) ---------------------------------------------
t = sp.symbols('t', positive=True)
mp.mp.dps = 20
def loop(bv, n=1, mch=1, a=2):                                     # winding n, charge mch, beta=bv, M0=1
    c = n*bv/(2*mch); pw = a-mp.mpf(5)/2                          # T=c e^r, smooth double-exponential integrand
    return bv*(4*mp.pi)**mp.mpf(-2.5)*c**pw*mp.quad(lambda r: mp.exp(pw*r-n*mch*bv*mp.cosh(r)), [-8, -2, -1, -.5, -.2, 0, .2, .5, 1, 2, 8])
for bv in (1, 4, 9):
    for n, mch in ((1, 1), (2, 1), (1, 3), (2, 2)):
        assert abs(loop(mp.mpf(bv), n, mch)*16*mp.pi**2*n*mp.exp(n*mch*bv)-1) < 1e-8
assert abs(loop(mp.mpf(4), a=1)/loop(mp.mpf(4))/(loop(mp.mpf(9), a=1)/loop(mp.mpf(9)))-1) > .1   # a=1 would fail
ok("num", "two-insertion loop = e^(-n m b)/(16 pi^2 n) exactly: no 1/b at all, divisor weight 1/n as in LSWY")

# 4. ---- second method: Hamiltonian supertrace over the 16 states, no off-shell input -------------------------
gs = [kr(*([sz]*k+[p]+[np.eye(2)]*(3-k))) for k in range(4) for p in (sx, sy)]
A4 = gs[0]@gs[1]@gs[2]@gs[3]; B4 = gs[4]@gs[5]@gs[6]@gs[7]; S8 = A4@B4
chi = S8 if np.allclose(S8@S8, np.eye(16)) else 1j*S8
def str44(u, bv, X):                                               # theta^4 in each of two photon pairs: W=u S^4+u S'^4
    w, V = np.linalg.eigh(u*(A4+B4)); D = np.exp(-bv*np.sqrt(1+X-w))
    return np.trace(chi@(V*D)@V.conj().T).real
def E08(u0, u8, X):                                                # theta^0 and theta^8: roots of the mass-shell condition
    F = lambda e: X+1-e*e-u0*(e+1)**2-u8/(e+1)**2
    return mp.findroot(F, mp.sqrt(1+X)-u0-u8/4)
def row44(bv):
    d = .02; f2 = lambda X: (str44(d, bv, X)/d**2*4-str44(2*d, bv, X)/(2*d)**2)/3
    return quad(lambda X: X*f2(X), 0, 60/bv+40/bv**2+4, limit=200)[0]/16/(4*np.pi)**2
def row08(bv, u0=0.0):                                             # d/du8 then d/du0 with exact energies
    def I(z):
        def w(X):
            e = (-z+mp.sqrt(1+(1+z)*X))/(1+z); p = e+1             # exact E(P) at flux z
            return X*bv*mp.exp(-bv*e)*p**-2/(2*(e+z*p))            # -beta dE/du8
        return mp.quad(w, [0, 1/mp.mpf(bv), 4/mp.mpf(bv), 15/mp.mpf(bv), 50/mp.mpf(bv)+30])
    return mp.diff(I, u0, h=mp.mpf('1e-4'))/(4*mp.pi)**2
e1 = E08(.1, 1e-7, .4); e0 = E08(.1, 0, .4); p = e0+1
assert abs((e1-e0)/1e-7+p**-2/(2*(e0+.1*p))) < 1e-5
for bv in (3., 8.):
    ex = float(mp.exp(-bv)/(16*mp.pi**2))
    assert abs(row44(bv)/ex-1) < 2e-4 and abs(row08(bv)/ex-1) < 1e-5, (row44(bv)/ex, row08(bv)/ex)
for bv, z in ((3., .2), (6., .35)):
    assert abs(row08(bv, z)*16*mp.pi**2*mp.exp(bv*(1-z)/(1+z))-1) < 1e-5
X = sp.symbols('X', positive=True); gX = sp.exp(-beta*sp.sqrt(1+X))
assert sp.simplify(sp.diff(X*sp.diff(gX, X)-gX, X)-X*sp.diff(gX, X, 2)) == 0
ok("num", "on-shell 16-state traces (4+4 and 0+8 thetas) both give e^(-b)/(16 pi^2); at finite flux exactly e^(-bM(f))/(16 pi^2)")
ok("exact", "reason: int X dX g''(X) = g(0), a total derivative over four momenta, localised at P=0")

# 5. ---- the map from REVERSE's equal-time trace to the amplitude --------------------------------------------
u = sp.symbols('u', positive=True); F = sp.symbols('F')            # u=1/b, F=f^2
def quart(w):                                                      # quartic flux row with weight w(E) at the on-shell energy
    s = sp.symbols('s', positive=True)                             # E=Emin+s u(1+F)... P^2=(E+1)[(E-1)+F(E+1)]
    Emin = (1-F)/(1+F); e = Emin+u*s
    P2 = (e+1)*((e-1)+F*(e+1)); dP2 = sp.diff(P2, s)
    integrand = sp.expand(P2*dP2)*w(e)*sp.exp(-(Emin-1)/u).subs(F, F)
    pre = sp.series(sp.exp(2*F/(1+F)/u), F, 0, 3).removeO()
    poly = sp.expand(P2*dP2)*w(e)
    poly = sum(sp.diff(poly, F, k).subs(F, 0)*F**k/sp.factorial(k) for k in range(3))
    c = sp.expand(pre*poly).coeff(F, 2)
    c = sp.series(sp.simplify(c), u, 0, 3).removeO() if c.has(u) else c
    c = sp.expand(c); return sp.expand(sum(c.coeff(s, k)*sp.factorial(k) for k in range(0, 14)))
def norm(r): r = sp.expand(r); lo = min(m[0] for m in sp.Poly(r*u**4, u).monoms())-4; return [sp.nsimplify(r.coeff(u, lo+j)/r.coeff(u, lo)) for j in range(3)]
for pw in (-4, 0, 4): assert norm(quart(lambda e: (e+1)**pw))[:2] == [1, 2]
ok("exact", "literal trace: absolute quartic row 1+2/b+... for powers -4,0,4 (agrees with REVIEW-COUNT)")
Z_ = sp.symbols('Z_', positive=True)
def lap(pw, J=5): return lambda e: sum(u**j*sp.diff(Z_**pw, Z_, j) for j in range(J)).subs(Z_, e+1)
assert norm(quart(lap(-4))) == [1, 0, 0]
ok("exact", "source map: p_+^-4 -> sum_j beta^-j d_E^j p_+^-4 (time-ordering contacts); then the quartic row is 1+0/b+0/b^2")

# 6. ---- what each row measures, and contact terms -----------------------------------------------------------
s_, xi, kap, c4, eps = sp.symbols('s xi kappa c4 epsilon')
z = sp.symbols('z', positive=True)                                 # E=1+z/b
def n1(weight): return sp.simplify(sp.integrate(sp.series(weight.subs(E, 1+eps*z), eps, 0, 2).removeO().coeff(eps, 1)*sp.exp(-z), (z, 0, sp.oo)))
W = ((E+1)/2)**s_; r = (E-1)/(E+1)
R0, R1, R2 = n1(W), n1(W*(1+2*xi*r+kap*r)), n1(W*(1+4*xi*r+2*c4*r))
assert [sp.expand(q) for q in (R0, R1, R2)] == [s_/2, s_/2+xi+kap/2, s_/2+2*xi+c4]
# single/double insertion ratios used above, from the discontinuity of the four-momentum integral
D = sp.symbols('Delta', positive=True); Xv = sp.symbols('Xv', positive=True); L = sp.symbols('L', positive=True)
I12 = sp.series(sp.integrate(Xv/(Xv+D), (Xv, 0, L)), D, 0, 2)
dl = lambda q: sp.expand_log(sp.expand(q), force=True).coeff(sp.log(D))
i1 = dl(sp.integrate(Xv/(Xv+D), (Xv, 0, L))); i2 = dl(sp.integrate(Xv/(Xv+D)**2, (Xv, 0, L))); i3 = dl(sp.integrate(Xv**2/(Xv+D)**2, (Xv, 0, L)))
assert sp.simplify(i1/i2+D) == 0 and sp.simplify(i3/i2+2*D) == 0    # Delta=-(E-1)(E+1): ratios (E^2-1), 2(E^2-1)
ok("exact", "1/b coefficients: R^2: s/2;  D^2RF^2: s/2+xi+kappa/2;  D^4F^4: s/2+2xi+c4.  Exact algebra: s=xi=kappa=c4=0")
# a contact analytic in E (or P^2) at threshold gives integer powers; only a branch point gives a half-power
for q in (1, 2, 3): assert sp.simplify(sp.integrate((z*u)**q*sp.exp(-z), (z, 0, sp.oo))/u**q).is_number
assert sp.simplify(sp.integrate(sp.sqrt(z*u)*sp.exp(-z), (z, 0, sp.oo))-sp.sqrt(sp.pi*u)/2) == 0
ok("exact", "analytic contact -> integer powers of 1/b (Watson); |P|~(E-M0)^(1/2) -> sqrt(pi/b)/2")
# index defect i(w), w=b f^2, in exp(2bU) i/(2b)^2 : which rows see it
w, i1_, i2_ = sp.symbols('w i1 i2')
assert sp.expand(sp.series(sp.exp(2*w)*(1+i1_*w+i2_*w**2), w, 0, 3).removeO()).coeff(w, 2)/2 == 1+i1_+i2_/2
ok("exact", "a spectral defect 1+i1 w+i2 w^2 shifts D^4F^4 by i1+i2/2; D^2RF^2 sees i1/2 only, R^2 sees neither")

# 7. ---- absolute size of all three rows: Gamma = e^(2 pi i tau)/(16 pi^2) int d^4x d^8theta U^2/2 ------------
al = sp.symbols('alpha', positive=True); Om = 1/(16*sp.pi**2); g42 = 2*sp.pi/y
T3 = y/(8*sp.pi**3*al**2); M0b = sp.symbols('M0', positive=True)
assert sp.simplify((M0b/(2*sp.pi*beta))**2*(4*M0b)**-4*2**4*(2*beta*M0b)**2-Om) == 0    # SOURCE measure = loop measure
s2 = sp.symbols('s2', positive=True); q2 = sp.symbols('q2', positive=True)
# R^2 (tau, taubar component) against the classical D3 amplitude T3 p^2/(2 y^2 q^2)
r0 = Om*(1/(2*y))**2*s2**2/(T3*s2/(2*y**2*q2))
# D^2RF^2 (taubar F F) against the classical vertex F^2/(8 pi);  f^2=(2 pi al)^2 F_{mn}F_{mn}/4
r1 = Om*(1/(2*y))*s2**2*(2*sp.pi*al)**2/4/(1/(8*sp.pi))
assert sp.simplify(r0/(s2*q2)-sp.pi*al**2/(4*y)) == 0 and sp.simplify(r1/s2**2-sp.pi*al**2/(4*y)) == 0
# LSWY f_1: zeta(2) y -> pi e^{2 pi i tau};  tree expansions in physical units (open pole at alpha' s=1)
S, T, UU = sp.symbols('S T V'); lg = lambda q: sum(sp.zeta(k)*q**k/k for k in (2, 3))
e1 = sp.exp(lg(S)-2*lg(S/2)); assert sp.simplify(sp.series(e1, S, 0, 3).removeO()-1-sp.zeta(2)*S**2/4) == 0
# closed two-point: Gamma(-S)Gamma(-T/4)/Gamma(1-S-T/4) = (4/ST)(1 - zeta(2) S T/4+...)
lam = sp.symbols('lam'); rat = sp.exp(lg(lam*S)+lg(lam*T/4)-lg(lam*(S+T/4)))
assert sp.simplify(sp.series(rat, lam, 0, 3).removeO().coeff(lam, 2)+sp.zeta(2)*S*T/4) == 0
# four photons: polarised U^2/2 with f^2=c0 F.F
k = lambda a: np.array(a, complex)
def FF(l1, l2):                                                    # dotted plane waves: F_i.F_j=+-[ij]^2
    return (l1[0]*l2[1]-l1[1]*l2[0])**2
c0 = (2*sp.pi*al)**2/4*g42; coef = Om*sp.Rational(1, 2)*c0**2*8     # U^2/2 -> 8*(c0^2/2) X, X=sum [ij]^2[kl]^2
assert sp.simplify(coef-sp.pi**4*al**4/y**2) == 0                   # X delta^8 = S Sigma, S=4K -> 4 pi^4
assert sp.simplify(4*coef-4*sp.pi**4*al**4/y**2) == 0
tree = 1/(2*T3); assert sp.simplify(coef/tree-sp.pi*al**2/(4*y)) == 0
ok("exact", "instanton/classical = (pi/4) alpha'^2/y in all three rows; LSWY/HK value for two, SWY 4 pi^4 for the third")
# explicit: F.F for two same-helicity waves, and delta^8 X = S Sigma
def wave(l, lt, mu, mut):
    kk = np.outer(l, lt); ep = np.sqrt(2)*np.outer(mu, lt)/(l[0]*mu[1]-l[1]*mu[0]); return kk, ep
dot = lambda A, B: .5*(A[0, 0]*B[1, 1]+A[1, 1]*B[0, 0]-A[0, 1]*B[1, 0]-A[1, 0]*B[0, 1])
cx = lambda n: rng.normal(size=n)+1j*rng.normal(size=n)
a1, a2, t1, t2, m1, m2 = [cx(2) for _ in range(6)]
k1, e_1 = wave(a1, t1, m1, 0); k2, e_2 = wave(a2, t2, m2, 0)
val = 2*(dot(k1, k2)*dot(e_1, e_2)-dot(k1, e_2)*dot(e_1, k2))
assert np.isclose(abs(val), abs(FF(t1, t2)))                         # 2k1.k2=<12>[12] in this normalisation
la = [cx(2) for _ in range(4)]; an = lambda p_, q_: p_[0]*q_[1]-p_[1]*q_[0]
lt = [cx(2), cx(2)]; mat = np.array([la[2], la[3]]).T
rhs = -sum(np.outer(la[i], lt[i]) for i in range(2)); sol = np.linalg.solve(mat, rhs); lt += [sol[0], sol[1]]
A = lambda i, j: an(la[i], la[j]); B = lambda i, j: an(lt[i], lt[j]); sij = lambda i, j: A(i, j)*B(i, j)
Xs = B(0, 1)**2*B(2, 3)**2+B(0, 2)**2*B(1, 3)**2+B(0, 3)**2*B(1, 2)**2
assert np.isclose(A(2, 3)**4*Xs, B(0, 1)**2*A(2, 3)**2*(sij(0, 1)**2+sij(0, 2)**2+sij(0, 3)**2))
ok("num", "polarisation factors: F_i.F_j=[ij]^2, <34>^4 X = [12]^2<34>^2 (s^2+t^2+u^2)")
print("all checks passed")
