"""Blind check of the one-D-instanton / one-D3 superintegral. See BLIND.md.

Run: OMP_NUM_THREADS=1 python check_blind.py     (needs numpy, scipy, sympy; a few seconds)
Any failed check raises, so the exit code is nonzero.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import cmath
import itertools
import math
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import gammaln

def ok(cond, name):
    if not cond:
        raise SystemExit("FAIL: " + name)
    print("ok  ", name)

RNG = np.random.default_rng(367)

# ---------------------------------------------------------------- (a) closed form
A, B, C, D, E, F = LET = sp.symbols("A B C D E F")
j = sp.symbols("j", positive=True)
p0, p1, p2 = A + 2*B + F, A + 3*B + 2*C + 2*D + 2*E, B + 2*C + 4*E
P = lambda n: p0 + p1*n + p2*n**2
phi = (2/j*(P(-sp.Rational(1, 2)) + p1*j**2/4 + p2*j**4/16)*sp.erf(j/2)
       + sp.exp(-j**2/4)/sp.sqrt(sp.pi)*(p1 - p2/2 + p2*j**2/4))

ser = sp.expand(sp.series(sp.expand(phi*sp.exp(j**2/4)), j, 0, 9).removeO())
want = sum(P(n)*(j**2/4)**n/sp.gamma(n + sp.Rational(3, 2)) for n in range(5))
ok(sp.simplify(sp.expand(ser - want)) == 0, "(a) closed form reproduces the moments n=0..4")

def Z1_num(cf, J, rmax=11.0, n=600, m=60):
    """Direct (r, cos) quadrature of int f exp(-r^2+J.W) d^3W; J may be complex (rotated axis)."""
    x, wx = np.polynomial.legendre.leggauss(n)
    r = (x + 1)*rmax/2; wr = wx*rmax/2
    u, wu = np.polynomial.legendre.leggauss(m)
    R, U = np.meshgrid(r, u, indexing="ij"); z = J*R*U
    a, b, c, d, e, f = cf
    val = (a*R + b*R**3 + c*R*z + d*z/R + e*R*J**2 + f/R)*np.exp(-R**2 + z)*R**2
    return 2*math.pi*np.einsum("i,k,ik->", wr, wu, val)

phif = sp.lambdify((j,) + LET, phi, "math")
worst = 0
for _ in range(6):
    cf = RNG.normal(size=6); J = RNG.uniform(.3, 6)
    worst = max(worst, abs(Z1_num(cf, J)/(math.pi**1.5*math.exp(J*J/4)) - phif(J, *cf)))
ok(worst < 1e-9, "(a) closed form against direct quadrature, random coefficients")

k = [p2/8, p1/2, 2*P(-sp.Rational(1, 2))]
ok(sp.Matrix([[sp.diff(x, y) for y in LET] for x in k]).rank() == 3
   and sp.Matrix([[0, 0, sp.Rational(1, 8)], [0, sp.Rational(1, 2), 0], [2, -1, sp.Rational(1, 2)]]).det() != 0
   and sp.expand(k[2] - (A + 3*B/2 - C - 2*D + 2*F)) == 0, "(a) (p0,p1,p2)->(k0,k1,k-1) invertible")

# loop expansion: phi = exp(Laplacian/4) f at the saddle W=J/2, J held fixed in f
X = sp.symbols("x1:4", real=True); r_ = sp.sqrt(sum(x**2 for x in X)); q = sp.symbols("q", positive=True)
lap = lambda g: sum(sp.diff(g, x, 2) for x in X)
f0 = A*r_ + B*r_**3 + C*r_*q*X[2] + D*q*X[2]/r_ + E*r_*q**2 + F/r_
at = lambda g: sp.simplify(g.subs({X[0]: 0, X[1]: 0}).subs(X[2], q/2))
f1 = lap(f0); f2 = lap(f1); f3 = lap(f2)
tot = at(f0) + at(f1)/4 + at(f2)/32
ok(sp.simplify(tot - (k[0]*q**3 + k[1]*q + k[2]/q)) == 0 and sp.simplify(f3) == 0,
   "(a) tree+1+2 loops give the three terms; 3 loops and up vanish away from W=0")

# exponentially small tail: exp(j^2/4) E ~ -sum_{n>=1} P(-n) (4/j^2)^n / Gamma(3/2-n)
import mpmath as mp
mp.mp.dps = 60
cf = [mp.mpf(str(round(x, 6))) for x in RNG.normal(size=6)]
a, b, c, d, e, f = cf
q0, q1, q2 = a + 2*b + f, a + 3*b + 2*c + 2*d + 2*e, b + 2*c + 4*e
Pn = lambda n: q0 + q1*n + q2*n*n
J = mp.mpf(24)
tail = (-2/J*(Pn(mp.mpf(-1)/2) + q1*J**2/4 + q2*J**4/16)*mp.erfc(J/2)
        + mp.exp(-J**2/4)/mp.sqrt(mp.pi)*(q1 - q2/2 + q2*J**2/4))*mp.exp(J**2/4)
asym = -sum(Pn(-n)*(4/J**2)**n*mp.rgamma(mp.mpf(3)/2 - n) for n in range(1, 25))
ok(abs(tail - asym) < mp.mpf(10)**-20 and sp.expand(P(-1) - (F - 2*D + 2*E)) == 0,
   "(a) exponentially small part, leading coefficient P(-1)=F-2D+2E")

# ---------------------------------------------------------------- (b) counterexamples
sub = {A: 1, B: 0, C: 0, D: 0, E: 0, F: -sp.Rational(1, 2)}
ph = sp.simplify(phi.subs(sub))
ok(sp.simplify(ph - (j/2*sp.erf(j/2) + sp.exp(-j**2/4)/sp.sqrt(sp.pi))) == 0
   and all(sp.series(ph, j, 0, 10).removeO().coeff(j, n) == 0 for n in (1, 3, 5, 7, 9))
   and P(2).subs(sub) == sp.Rational(5, 2),
   "(b) f=r-1/(2r): smooth, terminating, nonzero, P(2)=5/2 -> claim FALSE")
u = quad(lambda r: 4*math.pi*r*math.sinh(2.*r)/2.*math.exp(-2*r*r), 0, 12)[0]
ok(abs(u - (math.pi/2)**1.5*math.exp(.5)) < 1e-10, "(b) f=exp(-r^2) gives pure E = 2^(-3/2) exp(-J^2/8)")

# ---------------------------------------------------------------- (c) supersymmetry
# commuting: w_a, v_a (v_a = eps_ab wbar^b), chi_1..6, Delta_1..3 ; odd: mu^A, mubar^A, lam^a_A
def eta(sd):
    out = []
    for c_ in range(3):
        m = np.zeros((4, 4), complex)
        for x_, y_ in itertools.product(range(3), repeat=2):
            m[x_, y_] = np.linalg.det(np.eye(3)[[c_, x_, y_]])
        m[c_, 3] = sd; m[3, c_] = -sd
        out.append(np.round(m.real).astype(complex))
    return out
SIG = eta(1) + [1j*m for m in eta(-1)]                    # Sigma^a_{AB}, antisymmetric
SIGB = [m.conj().T for m in SIG]
ok(all(np.allclose(SIG[a]@SIGB[b] + SIG[b]@SIGB[a], 2*(a == b)*np.eye(4))
       and np.allclose(SIG[a], -SIG[a].T) for a in range(6) for b in range(6)), "(c) SO(6) Sigma algebra")
PAU = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1]).astype(complex)]
EPS = np.array([[0, 1], [-1, 0]], complex)

W_, V_, CHI, DEL = (lambda a: ("w", a)), (lambda a: ("v", a)), (lambda a: ("c", a)), (lambda a: ("d", a))
MU, MB, LAM = (lambda a: ("m", a)), (lambda a: ("n", a)), (lambda a, B_: ("z", a, B_))
odd = lambda s: s[0] in "mnz"
def norm(fac, co):
    ev = tuple(sorted(s for s in fac if not odd(s))); od = [s for s in fac if odd(s)]
    if len(set(od)) < len(od): return None, 0
    inv = sum(od[a] > od[b] for a in range(len(od)) for b in range(a + 1, len(od)))
    return (ev, tuple(sorted(od))), co*(-1)**inv
def add(poly, fac, co):
    key, co = norm(fac, co)
    if key is not None and co != 0: poly[key] = poly.get(key, 0) + co
def vary(poly, dl):
    out = {}
    for (ev, od), co in poly.items():
        fac = list(ev) + list(od); sgn = 1
        for i, s in enumerate(fac):
            for t, ct in dl.get(s, []):
                add(out, fac[:i] + list(t) + fac[i+1:], co*ct*sgn)
            if odd(s): sgn = -sgn
    return {k_: v for k_, v in out.items() if abs(v) > 1e-12}

WB = {0: (V_(1), -1), 1: (V_(0), 1)}                      # wbar^1=-v_2, wbar^2=v_1
KAP = 2                                                   # SWY's 2 i chi mubar Sigma mu
def hyper_action():
    S = {}
    for a in range(2):
        s, c_ = WB[a]
        for i in range(6): add(S, [CHI(i), CHI(i), s, W_(a)], c_)
        for b in range(2):
            for c3 in range(3): add(S, [DEL(c3), s, W_(b)], -1j*c_*PAU[c3][a, b])
        for A_ in range(4):
            add(S, [MB(A_), LAM(a, A_), W_(a)], 1j); add(S, [MU(A_), LAM(a, A_), V_(a)], 1j)
    for i, A_, B_ in itertools.product(range(6), range(4), range(4)):
        add(S, [CHI(i), MB(A_), MU(B_)], 1j*KAP*SIG[i][A_, B_])
    return S
def delta(co, xi):                                        # xi^a_A commuting, delta odd
    a1, a2, a3, a4, a5, a6 = co; low = EPS @ xi; dl = {}
    for a in range(2):
        dl[W_(a)] = [((MU(A_),), a1*low[a, A_]) for A_ in range(4)]
        dl[V_(a)] = [((MB(A_),), a2*low[a, A_]) for A_ in range(4)]
    for A_ in range(4):
        dl[MU(A_)] = [((CHI(i), W_(a)), a3*(SIGB[i]@xi.T)[A_, a]) for i in range(6) for a in range(2)]
        dl[MB(A_)] = [((CHI(i), V_(a)), a4*(SIGB[i]@xi.T)[A_, a]) for i in range(6) for a in range(2)]
    for i in range(6):
        dl[CHI(i)] = [((LAM(a, A_),), a5*(low@SIGB[i])[a, A_]) for a in range(2) for A_ in range(4)]
    for a in range(2):
        for A_ in range(4):
            dl[LAM(a, A_)] = [((DEL(c3),), a6*(PAU[c3].T@xi)[a, A_]) for c3 in range(3)]
    return dl
S = hyper_action()
def dS_matrix(xi):
    cols = [vary(S, delta(np.eye(6)[i], xi)) for i in range(6)]
    keys = sorted(set().union(*cols), key=str)
    return np.array([[c_.get(k_, 0) for c_ in cols] for k_ in keys])
xis = [np.array([[(a, A_) == (a0, A0) for A_ in range(4)] for a in range(2)], complex)
       for a0 in range(2) for A0 in range(4)]
M = np.vstack([dS_matrix(x) for x in xis])
sv = np.linalg.svd(M)
ns = sv[2].conj()[np.sum(sv[1] > 1e-9):]
ok(len(ns) == 1, "(c) exactly one covariant solution, valid for all eight xi")
COEF = ns[0]/ns[0][0]
print("      (a1..a6) =", np.round(COEF, 6))
CO = tuple(complex(round(z.real, 9), round(z.imag, 9)) for z in COEF)
ok(all(abs(z) > 1e-9 for z in CO) and all(not vary(S, delta(CO, x)) for x in xis),
   "(c) delta S = 0 term by term with Delta=D-F arbitrary; D and F inert")
gx = RNG.integers(-3, 4, (2, 4)) + 1j*RNG.integers(-3, 4, (2, 4))
dl = delta(CO, gx)
ok(all(s not in t for s, ts in dl.items() for t, _ in ts), "(c) variation is divergence-free")
d2 = lambda s: vary(vary({(((), (s,)) if odd(s) else ((s,), ())): 1}, dl), dl)
ok(all(not d2(CHI(i)) for i in range(6)) and all(not d2(LAM(a, A_)) for a in range(2) for A_ in range(4)),
   "(c) delta^2 chi = delta^2 lambda = 0")
g1, g2 = d2(W_(0)), d2(V_(0))
ok(all(k_[0][1] == W_(0) for k_ in g1) and all(
    abs(v + g2[((k_[0][0], V_(0)), ())]) < 1e-9 for k_, v in g1.items()), "(c) delta^2 on w = U(1) rotation by chi")
# without the compensating shift: delta lambda = D xi while the hyper action sees D-F
bad = dict(dl)
for a in range(2):
    for A_ in range(4): bad[LAM(a, A_)] = dl[LAM(a, A_)] + [((), CO[5]*(PAU[2].T@gx)[a, A_])]
ok(bool(vary(S, bad)), "(c) the unshifted linear supersymmetry is broken by constant F")

# ---------------------------------------------------------------- (c) the integral
def pf(M_):
    M_ = np.array(M_, complex); n = len(M_); out = 1
    for i in range(0, n, 2):
        p = i + 1 + np.argmax(abs(M_[i, i+1:]))
        if abs(M_[i, p]) == 0: return 0
        if p != i + 1: M_[[i+1, p]] = M_[[p, i+1]]; M_[:, [i+1, p]] = M_[:, [p, i+1]]; out = -out
        out *= M_[i, i+1]
        t = M_[i, i+2:]/M_[i, i+1]
        M_[i+2:, i+2:] -= np.outer(t, M_[i+1, i+2:]) - np.outer(M_[i+1, i+2:], t)
    return out
ODD = [MU(a) for a in range(4)] + [MB(a) for a in range(4)] + [LAM(a, b) for a in range(2) for b in range(4)]
def fermion_matrix(w, chi):
    v = EPS @ w.conj(); val = {W_(a): w[a] for a in range(2)} | {V_(a): v[a] for a in range(2)} | {
        CHI(i): chi[i] for i in range(6)}
    m = np.zeros((16, 16), complex)
    for (ev, od), co in S.items():
        if od:
            x = co*np.prod([val[s] for s in ev]); a, b = map(ODD.index, od); m[a, b] += x; m[b, a] -= x
    return m
rat = []
for _ in range(5):
    w = RNG.normal(size=2) + 1j*RNG.normal(size=2); chi = RNG.normal(size=6)
    rat.append(pf(fermion_matrix(w, chi))/np.vdot(w, w).real**4)
ok(np.allclose(rat, rat[0]) and abs(abs(rat[0]) - 1) < 1e-9, "(c) lambda,mu Pfaffian = (wbar w)^4, no chi")
# lambda^8 after mu: Pf[(v.sigma eps) x (chi.Sigmabar)/chi^2] = (v^2)^2/chi^4
v = RNG.normal(size=3); chi = RNG.normal(size=6); c2 = chi@chi
big = np.kron(sum(v[c3]*PAU[c3] for c3 in range(3))@EPS, sum(chi[i]*SIGB[i] for i in range(6))/c2)
ok(np.allclose(big, -big.T) and abs(abs(pf(big)) - (v@v)**2/c2**2) < 1e-9, "(c) alternative lambda integral = biharmonic")

U, Y = sp.symbols("u y", positive=True)
g = 4*sp.pi**2/(U**2 + Y**2)                              # int d^4w exp(-u wbar w + i Delta.W), SWY measure
lapY = lambda h: sp.diff(Y**2*sp.diff(h, Y), Y)/Y**2
ok(sp.simplify(sp.diff(g, U, 4) - lapY(lapY(g))) == 0, "(c) d^4/du^4 and Laplacian^2 agree")
prim = U**2*sp.diff(g, U, 3) - 2*U*sp.diff(g, U, 2) + 2*sp.diff(g, U)
ok(sp.simplify(sp.diff(prim, U) - U**2*sp.diff(g, U, 4)) == 0 and prim.subs(U, 0) == 0
   and sp.limit(prim, U, sp.oo) == 0, "(c) I(Delta)=0 for Delta != 0: exact total derivative in u=chi^2")
s_ = sp.symbols("s", positive=True)
gt = sp.together((U**2*sp.diff(g, U, 4)).subs(Y, sp.I*s_))
ok(sp.simplify(sp.residue(gt, U, s_)) == 0, "(c) real source: tachyon pole chi^2=|Delta| has zero residue")
def smear(t):                                             # test function exp(-t Delta^2); value 1 at 0
    lu = np.arange(-16, 16, .04); lr = np.arange(-14, 5, .02)  # trapezium rule in log u, log r
    uu, rr = np.exp(lu)[:, None], np.exp(lr)[None, :]
    dens = (math.pi**3/2*uu**3)*(4*math.pi**2*rr**6)*(math.pi/t)**1.5*np.exp(-uu*rr - rr**2/(4*t))
    return dens.sum()*.04*.02
ok(all(abs(smear(t)/(8*math.pi**7) - 1) < 1e-6 for t in (.25, 1.)),
   "(c) smearing gives 8 pi^7 for two widths: I = 8 pi^7 delta^3(D-F)")

# ---------------------------------------------------------------- (d) three deformations
def moments(cf, nmax=3, R=1.0, N=32):
    """delta M_n/M_n from the Taylor coefficients of Z1 on a circle in complex |J|."""
    vals = [Z1_num(cf, R*cmath.exp(2j*math.pi*i/N)) for i in range(N)]
    out = []
    for n in range(nmax + 1):
        cn = sum(vals[i]*cmath.exp(-4j*math.pi*n*i/N) for i in range(N))/N/R**(2*n)
        out.append((cn/(math.pi**1.5/(4**n*math.factorial(n)))).real)
    return out
m2 = 16/(5*math.sqrt(math.pi))
cases = {"redefinition w->(1+..r)w of action, measure AND source": ((4, -2, 1, 0, 0, 0), 0.),
         "redefinition J-dependent (V=rJ)": ((0, 0, -2, 1, 1, 0), 0.),
         "same redefinition, source left linear": ((4, -2, 0, 0, 0, 0), -4*m2),
         "nonlinear source r J.W only (action untouched)": ((0, 0, 1, 0, 0, 0), 4*m2),
         "mass term A r": ((1, 0, 0, 0, 0, 0), m2),
         "terminating example r-1/(2r)": ((1, 0, 0, 0, 0, -.5), 5*m2/6)}
for name, (cf, exp_) in cases.items():
    mm = moments(cf)
    ok(abs(mm[2] - exp_) < 1e-8, f"(d) dM_2/M_2 = {mm[2]:+.6f} [n=0: {mm[0]:+.4f}]  {name}")

# Taub-NUT, R = moment map: measure V d^3R, mixing |K|^8, chi mass |K|^2 = 1/V.  c is finite here.
def TN(c_, ferm=True, source_n=2):
    def dens(r):
        V = 1/r + c_; K2 = 1/V
        w = np.array([math.sqrt(K2), 0], complex)         # tangent frame of length |K|
        P8 = abs(pf(fermion_matrix(w, np.array([.3, -.2, .5, .1, .7, -.4])))) if ferm else r**4
        return V*P8*K2**-3*math.exp(-r*r)*r**(2*source_n + 2)
    return quad(dens, 1e-9, 9, epsabs=1e-11)[0]
base = math.gamma(3.5)/2
ok(abs(TN(.7)/base - 1) < 1e-8 and abs(TN(.7, source_n=0)/(math.gamma(1.5)/2) - 1) < 1e-8,
   "(d) Taub-NUT with complete multiplet: M_2 and M_0 unchanged at finite c")
ok(abs((TN(1e-4, ferm=False)/base - 1)/1e-4 - 4*m2) < 2e-2, "(d) Taub-NUT without its fermion partner: dM_2/M_2 = 4 c m_2")
print("ALL CHECKS PASSED")
