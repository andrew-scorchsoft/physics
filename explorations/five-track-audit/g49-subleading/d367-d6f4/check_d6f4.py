"""Checks for D6F4.md: leading charge-one D^6F^4 on one D3-brane, SWY (2602.21281v1) conventions.
Every line of output is a test; exit status is nonzero if any fails.  alpha'=1 throughout."""
import itertools, sys
import numpy as np
import mpmath as mp

rng = np.random.default_rng(7)
bad = []
def ok(name, a, b, tol=1e-8):
    good = abs(a - b) <= tol * max(1, abs(b)); print("PASS" if good else "FAIL", name, a, b)
    if not good: bad.append(name)

# ---------- spinors: SWY (A.2)-(A.3): sigma^mu=(1,i tau), sigmabar=(1,-i tau)
I2 = np.eye(2); tau = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
sg = np.array([I2] + [1j * t for t in tau]); sb = np.array([I2] + [-1j * t for t in tau])
gam = np.zeros((4, 4, 4), complex); gam[:, :2, 2:] = sg; gam[:, 2:, :2] = sb
SIG = np.array([[(sg[m] @ sb[n] - sg[n] @ sb[m]) / 2 for n in range(4)] for m in range(4)])
SBAR = np.array([[(sb[m] @ sg[n] - sb[n] @ sg[m]) / 2 for n in range(4)] for m in range(4)])
eta = np.einsum('mnab,cba->cmn', SIG, tau) / 2j      # sigma^{mn}=i eta^c tau^c (3.11)
etab = np.einsum('mnab,cba->cmn', SBAR, tau) / 2j

def vec(l, lt):                                       # vector with v.sigma = l lt (null)
    return np.array([np.trace(np.outer(l, lt) @ sb[m]) / 2 for m in range(4)])
def spinors4():
    l = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); lt = np.zeros((4, 2), complex)
    lt[:2] = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    lt[2:] = -np.linalg.solve(l[2:].T, l[:2].T @ lt[:2]); return l, lt
def photon(l, lt, dotted):
    r = rng.normal(size=2) + 1j * rng.normal(size=2)
    return vec(r, lt) if dotted else vec(l, r)

# ---------- 1. two-photon disc: brute Wick expansion with ND zero modes
def S0(x, y): return np.sqrt(y / x) / (x - y)         # oscillator part of <psi psi>, x>y
def fermi(idx, xs):                                   # radially ordered psi's -> matrix
    if not idx: return np.eye(4, dtype=complex)
    m, x = idx[0], xs[0]; out = gam[m] / np.sqrt(2 * x) @ fermi(idx[1:], xs[1:])
    for j in range(1, len(idx)):
        if idx[j] == m and xs[j] != x:
            out = out + (-1) ** (j - 1) * S0(x, xs[j]) * fermi(idx[1:j] + idx[j+1:], xs[1:j] + xs[j+1:])
    return out
def disc2(e1, k1, x1, e2, k2, x2):
    """<V1(x1)V2(x2)> between w-bar and w, V=(i dX.e+2 k.psi e.psi)e^{ikX}; |..|^{2k1k2} stripped."""
    d1 = -2 * np.sqrt(x2 / x1) / (x1 - x2); d2 = -2 * np.sqrt(x1 / x2) / (x2 - x1)
    d12 = -(x1 + x2) / (np.sqrt(x1 * x2) * (x1 - x2) ** 2)
    r = range(4); one = lambda e, k, x: 2 * sum(k[a] * e[b] * fermi([a, b], [x, x]) for a in r for b in r)
    out = (-(e1 @ e2) * d12 + (e1 @ k2) * (e2 @ k1) * d1 * d2) * np.eye(4, dtype=complex)
    out = out - (e1 @ k2) * d1 * one(e2, k2, x2) - (e2 @ k1) * d2 * one(e1, k1, x1)
    A, B = ((e1, k1, x1), (e2, k2, x2)) if x1 > x2 else ((e2, k2, x2), (e1, k1, x1))
    for a, b, c, d in itertools.product(r, repeat=4):
        z = A[1][a] * A[0][b] * B[1][c] * B[0][d]
        out = out + 4 * z * fermi([a, b, c, d], [A[2], A[2], B[2], B[2]])
    return out[2:, 2:]                                # dotted block: w carries a dotted index
for case in ((True, True), (True, False)):
    l, lt = spinors4(); k = [vec(l[i], lt[i]) for i in range(2)]
    e = [photon(l[i], lt[i], case[i]) for i in range(2)]; kap = k[0] @ k[1]
    N = [2 * sum(k[i][a] * e[i][b] * (gam[a] @ gam[b])[2:, 2:] / 2 for a in range(4) for b in range(4)) for i in range(2)]
    Del = (e[0] @ k[1]) * (e[1] @ k[0]) - kap * (e[0] @ e[1])
    for t in (0.13, 0.6):
        # add both orderings t and 1/t (measure dt/t), then the total-derivative identity
        tot = t * disc2(e[0], k[0], 1., e[1], k[1], t) + disc2(e[0], k[0], 1., e[1], k[1], 1 / t) / t
        # subtract d/dlnt of e1.e2 sqrt(t)/(1-t) |..|^{2kap}, twice (one per ordering)
        td = 2 * (e[0] @ e[1]) * (np.sqrt(t) * (1 + t) / (1 - t) ** 2 - 4 * kap * t / (1 - t) ** 2)
        ok(f"disc integrand reduces to {{N1,N2}} dt/t, t={t}", abs(tot - td * I2 - (N[0] @ N[1] + N[1] @ N[0])).max(), 0, 1e-9)
    if case[1]: ok("{N1,N2}=4 Delta", abs(N[0] @ N[1] + N[1] @ N[0] - 4 * Del * I2).max(), 0, 1e-9)
    else: ok("undotted photon decouples", abs(Del) + abs(N[1]).max(), 0, 1e-9)

# ---------- 2. moduli integral: linear term in k1.k2; pole and stub
J = lambda a, d: mp.quad(lambda r: ((1 - r) / (1 + r)) ** a / r, [d, 0.5, 1])
for d in (1e-3, 1e-6):   # t>d^2; subtract only the L0=0 pole (region t<d^2 minus its residue is O(d))
    lin = mp.diff(lambda a: J(a, d) + mp.quad(lambda r: (((1 - r) / (1 + r)) ** a - 1) / r, [0, d]), 0)
    ok(f"d/da integral = -pi^2/4, cut {d}", float(lin), -np.pi ** 2 / 4, 1e-7)
# D12 = {N1,N2}/2 * int_0^inf dt/t P = {N1,N2}/2 * 4 J(2kap): linear part
c12 = 4 * (-np.pi ** 2 / 4) * 2 / 2                   # coefficient of (k1.k2){N1,N2}
ok("D12 = +(pi^2/2) s {N1,N2}", c12 * (-1 / 2), np.pi ** 2 / 2)

# ---------- 3. normalisation chain of (3.4)-(3.16) at tau2=1
b = 1 / (16 * np.pi ** 3)                             # alpha'^2 gYM(-1)^2/2, (2.24)
I = lambda n: float(mp.quad(lambda W: W ** n * mp.e ** (-b * W * W), [0, 10, 25, 60, 150]))
gs = 16 * np.pi ** 2.5                                # (A.35)
# (2.27) prefactor 2^-2 pi^-14, rebuilt from N_inst N_str and the chi, lambda Jacobians; (3.4) prints 2^-6, but (3.9) needs 2^-2
pre0 = 2.**6 * np.pi**-10 * 2.**-6 * np.pi**-2 * (2*np.pi)**6 / (2*np.pi)**8
ok('prefactor 2^-2 pi^-14', pre0, 2.**-2 * np.pi**-14, 1e-12)
go = (gs / np.pi**1.5)**.5                          # (A.33), p=3
ok('(3.7) = alpha prime gYM', 2**-1.5*np.pi**-.75*gs**.5, 2**-1.5*go)
pre = pre0 * (2**-1.5 * np.pi**-.75 * gs**.5)**2 * (2**-9.5 * np.pi**-.75 * gs**.5 / 24)**2
th = 3 * 2 ** 9                                       # (3.10)
lead = pre * th * np.pi ** 3 * 4 * np.pi ** 2 / 15 * I(6)
ok("prefactor of (3.14)", lead, 3 * 2 ** 5 / 24 ** 2 * np.pi ** 4, 1e-7)
# replace W^a W^b by D12 = (pi^2/2)s_ab * 2 N_a.N_b W0; two pairs share each channel
sub = pre * th * np.pi ** 3 * 4 * np.pi ** 2 / 3 * I(5) * np.pi ** 2 * 2

# ---------- 4. theta tensor and kinematics, explicit null momenta
def t8(F):
    tr = lambda *a: np.trace(np.linalg.multi_dot([F[i] for i in a]))
    return 8 * (tr(0, 1, 2, 3) + tr(0, 2, 1, 3) + tr(0, 1, 3, 2)) - 2 * (tr(0, 1) * tr(2, 3) + tr(0, 2) * tr(1, 3) + tr(0, 3) * tr(1, 2))
for trial in range(3):
    l, lt = spinors4(); k = [vec(l[i], lt[i]) for i in range(4)]
    e = [photon(l[i], lt[i], i < 2) for i in range(4)]
    s, t, u = (-2 * k[0] @ k[j] for j in (1, 2, 3))
    n1, n2 = (np.einsum('cmn,m,n->c', etab, e[i], k[i]) for i in (0, 1))
    # photon i=3,4 dressed by theta^4: index c1 (e,k), c3 (k,mu), d (mu,k)
    T = [np.einsum('c,xlm,dmn,l,n->cxd', np.einsum('cmn,m,n->c', eta, e[i], k[i]), eta, etab, k[i], k[i]) for i in (2, 3)]
    dl = np.eye(3)
    Th = (3 * np.einsum('ab,xy->axby', dl, dl) + 3 * np.einsum('ay,bx->axby', dl, dl) - 2 * np.einsum('ax,by->axby', dl, dl))
    M = np.einsum('axd,byg,axby->dg', T[0], T[1], Th)
    # orderings in (3.10): c1=a (V3), c2=b (V4), c3=x (V3), c4=y (V4)
    Xs = (n1 @ n2) * np.trace(M); Xt = n1 @ M @ n2; Xu = n2 @ M @ n1
    K = t8([(np.outer(e[i], k[i]) - np.outer(k[i], e[i])) / 2 for i in range(4)])
    A8 = lead * (Xs + Xt + Xu); A10 = sub * (s * Xs + t * Xt + u * Xu)
    ok("X_s:X_t = s^2:t^2", Xs / Xt, s * s / t / t)
    ok("(3.16): 4 pi^4 (s^2+t^2+u^2)K", A8 / K / (s*s + t*t + u*u), 4 * np.pi ** 4, 1e-6)
    ok("NEW: 32 pi^4 stu K", A10 / K / (s * t * u), 32 * np.pi ** 4, 1e-6)

# ---------- 5. tree (5.3) and the E_{3/2} completion
mp.mp.dps = 90; x, y = mp.mpf('0.3'), mp.mpf('0.5'); z = -x - y
G = lambda p, q: mp.gamma(-p) * mp.gamma(-q) / mp.gamma(1 - p - q)
tree = lambda q: G(x*q, y*q) + G(x*q, z*q) + G(y*q, z*q)
f = lambda q: (-tree(q) - mp.pi**2/2 - mp.pi**4/48*(x*x+y*y+z*z)*q**2) / q**3
ok("tree p^10 term (pi^2/2) zeta3 stu", float(f(mp.mpf('1e-8')) / (x*y*z)), float(mp.pi**2/2*mp.zeta(3)), 1e-6)
mp.mp.dps = 20; t2 = mp.mpf(3)                        # E_{3/2}: n=+-1 terms, Poisson resummed in m
mode = 4 * mp.quad(lambda v: mp.cos(2*mp.pi*v) * (t2/(v*v+t2*t2))**1.5, mp.linspace(0, 400, 801))
bess = 8 * mp.pi * mp.sqrt(t2) * mp.besselk(1, 2 * mp.pi * t2)
ok("charge-one mode of E_{3/2}", float(mode / bess), 1, 2e-3)
big = mp.mpf(10) ** 6
ok("its weak-coupling limit is 4 pi", float(8*mp.pi*mp.sqrt(big)*mp.besselk(1, 2*mp.pi*big)*mp.e**(2*mp.pi*big)), float(4*mp.pi), 1e-6)
# amplitude = 2^5 pi (pi^2/2) zeta3 tau2^{3/2} = 8 pi^3 * (2 zeta3 tau2^{3/2}) -> 8 pi^3 E_{3/2}
ok("completion 8 pi^3 * 4 pi", 8 * np.pi ** 3 * 4 * np.pi, 32 * np.pi ** 4)

# ---------- 6. annulus: order-s^3 modulus integrand is a pure sum of powers
gx, gw = np.polynomial.legendre.leggauss(300); v = (gx + 1) / 2; yy = .5 * v ** 5; wy = .5 * 5 * v ** 4 * gw / 2
for L in (0.3, 1.0, 3.0):
    m = np.arange(1, int(40 / L) + 5.); q = np.exp(-4 * L * m); c = np.cos(2 * np.pi * np.outer(yy, m))
    Gs = -2 * np.log(2 * np.sin(np.pi * yy)) + 4 * c @ (q / (1 - q) / m) + L / 2
    Go = 4 * c @ (np.exp(-2 * L * m) / (1 - q) / m) - L / 2
    av = lambda h: 2 * (wy * h).sum()
    ok(f"signed <G> = L/2, L={L}", av(Gs - Go) / 2, L / 2)
    ok(f"signed <G^2> = zeta(2), L={L}", av(Gs ** 2 - Go ** 2) / 2, np.pi ** 2 / 6)

print("FAILED:" if bad else "all passed", *bad); sys.exit(bool(bad))
