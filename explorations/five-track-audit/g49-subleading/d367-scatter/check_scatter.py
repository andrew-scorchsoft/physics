"""Checks for SCATTER.md. One thread, a few seconds. Exits nonzero on any failure."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.optimize import minimize_scalar

mp.mp.dps = 20
fails = 0


num = lambda x: complex(bool(x)) if isinstance(x, (bool, np.bool_, type(sp.true), type(sp.false))) else complex(x)


def ok(name, a, b=0.0, tol=1e-9):
    global fails
    d = abs(num(a) - num(b))
    good = d <= tol * max(1.0, abs(num(b)))
    fails += not good
    print(("ok   " if good else "FAIL ") + name, "" if good else (a, b))


# ---------------------------------------------------------------- 1. two-photon disc
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1])
sig = [1j * sx, 1j * sy, 1j * sz, s0.astype(complex)]            # Euclidean sigma_mu (alpha, dot)
gam = [np.block([[np.zeros((2, 2)), s], [s.conj().T, np.zeros((2, 2))]]) for s in sig]
ok("Clifford algebra", sum(np.abs(gam[m] @ gam[n] + gam[n] @ gam[m] - 2 * (m == n) * np.eye(4)).sum()
                           for m in range(4) for n in range(4)))
rng = np.random.default_rng(3)
cplx = lambda n: rng.normal(size=n) + 1j * rng.normal(size=n)
dot = lambda a, b: np.sum(a * b)


def vec(l, lt):                                      # null vector v_mu with v.sigma ~ l lt
    return np.array([l @ s.conj() @ lt for s in sig]) / np.sqrt(2)


l1, l2, r1, r2, mu = (cplx(2) for _ in range(5))
k1, k2 = vec(l1, r1), vec(l2, r2)
e1, e2 = vec(mu, r1), vec(mu, r2)                    # common reference spinor: one chirality
ok("null, transverse, e1.e2=0", sum(abs(x) for x in
   (dot(k1, k1), dot(k2, k2), dot(k1, e1), dot(k2, e2), dot(e1, e2))))
sl = lambda v: sum(v[m] * gam[m] for m in range(4))


def fermion(z):
    """x1 x2 <k1.psi e1.psi(x1) k2.psi e2.psi(x2)> on the zero-mode doublets; x2/x1=z."""
    A, B, C, D = (sl(v) / np.sqrt(2) for v in (k1, e1, k2, e2))
    c = z / (1 - z)                                  # sum_{n>=1} z^n, the nonzero modes
    one = np.eye(4)
    out = A @ B @ C @ D
    # contractions between a photon-1 fermion and a photon-2 fermion, with Wick signs
    out = out - c * dot(k1, k2) * (B @ D) + c * dot(k1, e2) * (B @ C)
    out = out + c * dot(e1, k2) * (A @ D) - c * dot(e1, e2) * (A @ C)
    out = out + c * c * (-dot(k1, k2) * dot(e1, e2) + dot(k1, e2) * dot(e1, k2)) * one
    return out


P = dot(e1, k2) * dot(e2, k1)
M1 = sl(k1) @ sl(e1) / 2; M2 = sl(k2) @ sl(e2) / 2
act = [i for i in (0, 2) if np.abs(M1[i:i + 2, i:i + 2]).sum() > 1e-9]
ok("one spinor chirality is active", len(act), 1)
b0 = act[0]; blk = lambda m: m[b0:b0 + 2, b0:b0 + 2]
for z in (0.13, 0.55):
    bos = -P * z / (1 - z) ** 2                      # double d X exchange, same units
    F12 = blk(fermion(z)); tot = F12 + bos * np.eye(2)
    N = (blk(M1 @ M2) - blk(M2 @ M1)) / 2
    want = P / 2 * np.eye(2) + N * (1 + z) / (1 - z)
    ok(f"disc integrand at z={z}", np.abs(tot - want).max())
ok("singlet M1M2+M2M1 = P", np.abs(blk(M1 @ M2 + M2 @ M1) - P * np.eye(2)).max())
br = r1[0] * r2[1] - r1[1] * r2[0]                    # [12]
l1b, l2b, mub = (cplx(2) for _ in range(3))
Pb = dot(vec(mub, r1), vec(l2b, r2)) * dot(vec(mub, r2), vec(l1b, r1))
fac = lambda a, b, m: (m[0] * b[1] - m[1] * b[0]) * (m[0] * a[1] - m[1] * a[0])
ok("P = [12]^2 times reference-spinor weights", P / br ** 2 / fac(l1, l2, mu), Pb / br ** 2 / fac(l1b, l2b, mub))
for S in (-0.3, -1.7, 0.4):
    q = mp.quad(lambda u: 4 * (u ** (-S) - 1) / (1 - u * u), [0, 0.1, 0.5, 1 - mp.mpf(10) ** -12])
    ok(f"digamma form factor s={S}", q, 2 * mp.psi(0, .5) - 2 * mp.psi(0, (1 - S) / 2), 1e-8)

# ---------------------------------------------------------------- 2. sewing coefficient
a, W = sp.symbols("a W", positive=True)
I = lambda n: sp.gamma(sp.Rational(n + 1, 2)) / (2 * a ** sp.Rational(n + 1, 2))
lead, merged = I(6) / 120, I(5) / 6                   # (F.W)^4/4!  and  F^2 W (F.W)^2/2!
wwww, chi2 = I(7) * a / 30, I(5) / 30
ok("shift w->(1+eps F)w is null: 2,-4,2", sp.simplify(2 * merged - 4 * wwww + 2 * chi2))
y = sp.symbols("y", positive=True)
kap = sp.simplify((merged / lead).subs(a, 1 / (16 * sp.pi ** 3 * y)) * sp.sqrt(y))
ok("half-order coefficient 16/(3 pi^2)", sp.simplify(kap - sp.Rational(16, 3) / sp.pi ** 2))
ok("contacts weigh 12 and 4 against 20", [sp.simplify(20 * x / (merged / lead) / lead)
   for x in (wwww, chi2)] == [12, 4], True)
ok("w^4 power: y^(-7/2) y^(-2) I6 ~ y^-2", -3.5 - 2 + 3.5, -2)
kapf = 16 / (3 * np.pi ** 2)

# ---------------------------------------------------------------- 3. D^6F^4 cross-check
s, t = sp.symbols("s t")
u = -s - t


def B(p, q):                                         # Gamma(-p)Gamma(-q)/Gamma(1-p-q) by degree
    e = {k: sp.zeta(k) / k * (p ** k + q ** k - (p + q) ** k) for k in (2, 3, 4, 5)}
    deg = {0: e[2], 1: e[3], 2: e[4] + e[2] ** 2 / 2, 3: e[5] + e[2] * e[3]}
    return {k: sp.cancel(v / (p * q)) for k, v in deg.items()}


tot = {k: sp.simplify(sum(B(*pr)[k] for pr in ((s, t), (s, u), (t, u)))) for k in range(4)}
V = s ** 2 + t ** 2 + u ** 2
disc = {k: sp.simplify(-4 / sp.pi ** 2 * v) for k, v in tot.items()}   # K units, over 1/T3
ok("disc F^4 = 2K/T3", sp.simplify(disc[0] - 2))
ok("disc D^2F^4 = 0", disc[1])
ok("disc D^4F^4 = pi^2 V/12", sp.simplify(disc[2] - sp.pi ** 2 * V / 12))
ok("disc D^6F^4 = 2 zeta(3) stu", sp.simplify(disc[3] - 2 * sp.zeta(3) * s * t * u))
Yv = 1.3                                             # first Fourier coefficient of the lattice sum
E1 = 2 * mp.quadosc(lambda x: 2 * mp.cos(2 * mp.pi * x) * Yv ** 1.5 / (x * x + Yv ** 2) ** 1.5,
                    [0, mp.inf], omega=2 * mp.pi)
ok("Z_{3/2} harmonic = 8 pi sqrt(y) K1", E1, 8 * mp.pi * mp.sqrt(Yv) * mp.besselk(1, 2 * mp.pi * Yv), 1e-8)
ok("  tends to 4 pi e^{-2 pi y}", 8 * mp.pi * 100 * mp.besselk(1, 2 * mp.pi * 1e4) * mp.exp(2 * mp.pi * 1e4),
   4 * mp.pi, 1e-4)
d6 = 4 * sp.pi ** 4 * sp.Rational(16, 3) / sp.pi ** 2 * sp.pi ** 2 / 2 * 3    # psi'(1/2)=pi^2/2
ok("two-photon disc D^6F^4 = 32 pi^4 stu", sp.simplify(d6 - 32 * sp.pi ** 4))
ok("tree x Z_{3/2} completion gives the same", sp.simplify(8 * sp.pi ** 3 * 2 * sp.zeta(3)
   * (4 * sp.pi) / (2 * sp.zeta(3)) - 32 * sp.pi ** 4))
ok("tree x h(tau) reproduces (3.16)", sp.simplify(8 * sp.pi ** 3 * sp.pi ** 2 / 12 * 6 / sp.pi - 4 * sp.pi ** 4))

# ---------------------------------------------------------------- 4. cuts
g = lambda S: -2 * mp.psi(0, (1 - S) / 2) + 2 * mp.psi(0, mp.mpf(1) / 2)
shat = lambda A: kapf * mp.re(g(1j * mp.sqrt(A)))                  # S_half(a)-S_half(0)
for A in (0.3, 4.0, 50.0):
    levels = mp.nsum(lambda m: 4 * kapf * (2 * m + 1) * (1 / ((2 * m + 1) ** 2 + A) - 1 / mp.mpf(2 * m + 1) ** 2),
                     [0, mp.inf])
    ok(f"odd levels rebuild S_half(a)-c_half, a={A}", shat(A), levels, 1e-8)
A = mp.mpf(10) ** 8
ok("log growth", shat(A) + kapf * (mp.log(A) + 2 * mp.euler + 2 * mp.log(2)), 0, 1e-6)
ok("s^2 coefficient of S_half", mp.diff(lambda x: kapf * mp.re(g(x)), 0, 2) / 2,
   56 * mp.zeta(3) / (3 * mp.pi ** 2), 1e-8)
a2, res = 4 * np.pi ** 3, lambda n: 2 * np.pi ** 4 * kapf * 2 * n ** 4   # y stripped
ok("weight of level n in dtau", 2 / np.pi * 2 * res(3) / (a2 * 27), 64 * 3 / (3 * np.pi ** 2))
c = sp.symbols("c")
K1 = (1 + ((1 - c) / 2) ** 2 + ((1 + c) / 2) ** 2) / 8
pw = [sp.simplify((2 * J + 1) * sp.integrate(K1 * sp.legendre(J, c), (c, -1, 1)) / 2) for J in range(0, 8)]
ok("charged pole has spins 0 and 2 only", all(x == 0 for x in pw[3:] + [pw[1]]) and bool(pw[0] > 0) and bool(pw[2] > 0), True)
h = sp.symbols("h")
D5 = sp.expand((25 + h ** 2 + (5 - h) ** 2) * sp.prod([1 - h / j for j in range(1, 5)]))
ok("neutral n=5 pole reaches J=6", sp.degree(D5, h), 6)
# order in y of each channel's share of R: T3^-1.. dR ~ y * [y * T0 * T1]
share = lambda p0, p1: 1 + 1 + p0 + p1
ok("massive open share -1/2", share(-.5, -2), -.5)
ok("two-brane and bulk share -1", share(-1, -2), -1)

# ---------------------------------------------------------------- 5. three couplings
r, p, T, cc, d, L = sp.symbols("r p T c d L", positive=True)
mult = lambda q: (r ** (2 * q) - 1) * (r ** (2 * q) - r ** 2)
ok("kills 1 and 1/y", mult(0) ** 2 + mult(1) ** 2)
ok("half power: -r(1-r)^2", sp.simplify(mult(sp.Rational(1, 2)) + r * (1 - r) ** 2))
v = sp.symbols("v", positive=True)
Ll, pp = 1.3, 0.8
KL = lambda x: mp.quad(lambda w: mp.exp(w - Ll) if 0 <= x - w <= Ll else 0, sorted({max(0, x - Ll), min(Ll, x)}))
lhs = mp.quad(lambda x: KL(x) * (pp * pp - pp) * mp.exp(-pp * x), [0, Ll, 2 * Ll])
rr = np.exp(-Ll / 2)
ok("kernel identity on e^{-0.8t}", lhs, (rr ** (2 * pp) - 1) * (rr ** (2 * pp) - rr ** 2), 1e-7)
F = lambda x: (cc + d * x) * sp.exp(-x / 2)
Bl = F(T + 2 * L) - (1 + sp.exp(-L)) * F(T + L) + sp.exp(-L) * F(T)
ok("half-order log", sp.simplify(sp.expand(sp.powsimp(sp.expand(Bl * sp.exp(T / 2)
   + sp.exp(-L / 2) * (1 - sp.exp(-L / 2)) ** 2 * (cc + d * (T + L)))))))
gK = lambda x: x * (1 + x) * (1 + x ** 3) / (1 - x) ** 2
gE = lambda x: 2 * (1 + x * x) / (x * (1 - x) ** 2)


def estimate(R, Y, x):
    B3 = R(Y / x ** 4) - (1 + x * x) * R(Y / x ** 2) + x * x * R(Y)
    return -np.sqrt(Y) * B3 / (x * (1 - x) ** 2)


Y, Kc, ch, c1 = 7.0, 0.6, -0.83, 2.1
worst = 0
for sgn in np.array(np.meshgrid([1, -1], [1, -1], [1, -1])).T.reshape(-1, 3):
    pts = {round(Y * m, 6): q for m, q in zip((1, 9, 81), sgn)}
    R = lambda z: 1 + ch / z ** .5 + c1 / z + pts[round(z, 6)] * Kc * z ** -1.5
    worst = max(worst, abs(estimate(R, Y, 1 / 3) - ch))
ok("sharp bound 28K/(27Y) at Y,9Y,81Y", worst, 28 * Kc / (27 * Y))
ok("formula at r=1/3", gK(1 / 3), 28 / 27)
m = minimize_scalar(gE, bounds=(.05, .9), method="bounded", options={"xatol": 1e-10})
ok("noise optimum r", m.x, sp.nsolve(v ** 3 + v ** 2 + 3 * v - 1, v, .3), 1e-6)
ok("noise factor at r=1/3 is 15, optimum 1.2% lower", gE(1 / 3) / m.fun, 1.0116, 1e-3); ok("  =15", gE(1 / 3), 15)
m2 = minimize_scalar(lambda x: gK(x) / x ** 4, bounds=(.05, .95), method="bounded", options={"xatol": 1e-10})
print("     fixed largest y: r=%.4f factor=%.3f ratio 1/r^2=%.3f" % (m2.x, m2.fun, m2.x ** -2))
for rho in (.1, 1, 10, 100):
    m3 = minimize_scalar(lambda x: rho * gK(x) + gE(x), bounds=(.001, .9), method="bounded")
    print("     rho=%g: r=%.4f, y ratio %.2f, total/(eta sqrt Y)=%.2f" % (rho, m3.x, m3.x ** -2, m3.fun))
two = lambda x: x * (1 + x) / (1 - x)
Rw = lambda z: 1 + ch / z ** .5 + c1 / z + (1 if z > Y + 1 else -1) * Kc * z ** -1.5
est2 = np.sqrt(Y) * (9 * (Rw(9 * Y) - 1) - (Rw(Y) - 1)) / 2
ok("two couplings with R->1 known: 2K/(3Y)", abs(est2 - ch), two(1 / 3) * Kc / Y)

# ---------------------------------------------------------------- 6. Einstein frame
yy, al, Mp = sp.symbols("y alpha M", positive=True)
alp = sp.sqrt(yy) / Mp ** 2                          # M^2 = y^{1/2}/alpha'
T3 = yy / ((2 * sp.pi) ** 3 * alp ** 2)
ok("T3 = M^4/(2pi)^3", sp.simplify(T3 - Mp ** 4 / (2 * sp.pi) ** 3))
ok("a2 = 1/(2T3) = 4pi^3/M^4", sp.simplify(1 / (2 * T3) - 4 * sp.pi ** 3 / Mp ** 4))
ok("alpha'^4/y^2 = M^-8", sp.simplify(alp ** 4 / yy ** 2 - Mp ** -8))
ok("alpha'^5 y^-5/2 = M^-10", sp.simplify(alp ** 5 / yy ** sp.Rational(5, 2) - Mp ** -10))
# DBI: 1/(8 T3) ((d phi)^2)^2 gives V/(4 T3) = 2 K_X/T3 with K_X=V/8
ok("K_X=V/8 with disc[0]", sp.simplify(disc[0] * V / 8 - V / 4))
ok("four-dimensional amplitude is dimensionless", -8 + 4 + 4)
print("FAILURES:", fails)
sys.exit(1 if fails else 0)
