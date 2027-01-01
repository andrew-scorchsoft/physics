"""Blind check: slopes S_0, S_1, S_2 of the D(-1)/D3 cylinder with dotted flux and eight lambda modes.

L_0 = chi^2 + s*eps + N, u = chi^2, tan(pi eps) = 2 pi alpha' F. Runs in well under a minute.
"""
import itertools
import numpy as np
import mpmath as mp
import sympy as sp

mp.mp.dps = 30

# ---------------------------------------------------------------- 1. light modes, direct Grassmann integral
def gmul(a, b):
    out = {}
    for (m, x), (n, y) in itertools.product(a.items(), b.items()):
        if m & n:
            continue
        s, k = 0, m >> 1
        while k:
            s += bin(k & n).count("1")
            k >>= 1
        out[m | n] = out.get(m | n, 0) + (-x * y if s & 1 else x * y)
    return out

def gadd(a, b, c=1.0):
    out = dict(a)
    for m, y in b.items():
        out[m] = out.get(m, 0) + c * y
    return out

tau = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex)]
e2 = np.array([[0, 1], [-1, 0]], complex)
I2 = np.eye(2)
# six antisymmetric 4x4 Sigma^a ('t Hooft symbols, second set times i); Sbar^a Sigma^b + Sbar^b Sigma^a = 2 delta
Sig = [np.kron(tau[0], e2), np.kron(tau[2], e2), np.kron(e2, I2),
       1j * np.kron(e2, tau[0]), 1j * np.kron(e2, tau[2]), 1j * np.kron(I2, e2)]
for a in range(6):
    assert np.allclose(Sig[a], -Sig[a].T)
    for b in range(6):
        ac = Sig[a].conj().T @ Sig[b] + Sig[b].conj().T @ Sig[a]
        assert np.allclose(ac, 2 * (a == b) * np.eye(4))

def bilinear(M):
    """lambda^T M lambda for an 8x8 symmetric-or-not matrix; only the antisymmetric part survives."""
    out = {}
    for i in range(8):
        for j in range(i + 1, 8):
            v = M[i, j] - M[j, i]
            if abs(v) > 1e-14:
                out[(1 << i) | (1 << j)] = v
    return out

rng = np.random.default_rng(3)
# the SU(2)-singlet lambda epsilon Sigma^a lambda, which a lambda-lambda collision could produce, vanishes identically
for a in range(6):
    assert not bilinear(np.kron(e2, Sig[a]))

def light_direct(chi, f):
    """Top lambda^8 part of Z = 1/(1-(f+L)^2/chi^4), by powers f^0, f^2, f^4; L^c = lambda tau^c eps chi.Sigma lambda/chi^2."""
    c2 = chi @ chi
    S = sum(chi[a] * Sig[a] for a in range(6))
    L = [bilinear(np.kron(tau[c] @ e2, S) / c2) for c in range(3)]
    res = []
    def top(s, kmax):
        X = {}
        for c in range(3):
            v = gadd({0: s * f[c]}, L[c])
            X = gadd(X, gmul(v, v))
        out, P = [], {0: 1.0}
        for k in range(kmax + 1):
            out.append(P.get(255, 0) / c2 ** (2 * k))
            P = gmul(P, X)
        return out
    # at order k the lambda^8 part scales exactly as s^{2k-4}
    t = top(1.0, 4)
    assert abs(t[0]) + abs(t[1]) < 1e-12
    return [t[2], t[3], t[4]]

def light_ward_poly(n):
    p = -4 * (n + 2)                         # Laplacian squared in six dimensions on r^p
    return p * (p + 4) * (p - 2) * (p + 2)

norms = []
for _ in range(3):
    chi, f = rng.normal(size=6), rng.normal(size=3)
    c2, f2 = chi @ chi, f @ f
    d = light_direct(chi, f)
    norms.append([d[n] / (light_ward_poly(n) * f2 ** n * c2 ** (-(6 + 2 * n))) for n in range(3)])
norms = np.array(norms)
assert np.allclose(norms, norms[0, 0], rtol=1e-9), norms
# third route: SWY's own (wbar w)^4 after mu, lambda, then int d^4w (W.f)^{2n}/(2n)! exp(-chi^2 W0)
swy = [sp.gamma(2 * n + 6) / sp.factorial(2 * n + 1) for n in range(3)]
assert [s / swy[0] for s in swy] == [sp.Rational(light_ward_poly(n), light_ward_poly(0)) for n in range(3)]
print("light: Ward = direct Grassmann = SWY w-integral; T_0:T_1:T_2 =", [str(s / swy[0]) for s in swy])

# ---------------------------------------------------------------- 2. exact cylinder integrand
def NS_R(t, e):
    """Oscillator traces built mode by mode: two planes with boson moding 1/2+-eps, GSO keeping +-eps."""
    q = mp.exp(-2 * mp.pi * t); h = mp.mpf(1) / 2
    N = int(mp.ceil(40 / (2 * mp.pi * t))) + 3
    def prod(g): return mp.fprod(g(n) for n in range(N))
    bos = prod(lambda n: (1 - q ** (n + 1)) ** -4 * ((1 - q ** (n + h + e)) * (1 - q ** (n + h - e))) ** -2)
    ns = lambda s: q ** (-e) * prod(lambda n: (1 + s * q ** (n + h)) ** 4 * ((1 + s * q ** (n + e)) * (1 + s * q ** (n + 1 - e))) ** 2)
    r = 4 * prod(lambda n: (1 + q ** (n + 1)) ** 4 * ((1 + q ** (n + h + e)) * (1 + q ** (n + h - e))) ** 2)
    return bos * (ns(1) + ns(-1)) / 2, bos * r / 2

def G(t, e):
    """Supersymmetric form, up to sign: theta1(it/2)^2 theta1(i t eps)^2/(theta1 theta1 eta^6), fast in both channels."""
    pi = mp.pi
    if t >= 1:
        q = mp.exp(-2 * pi * t); N = int(mp.ceil(75 / (2 * pi * t))) + 2
        y = mp.exp(-2 * pi * t * e); r = mp.sqrt(q)
        pre = 4 * mp.sinh(pi * t * e) ** 2 * (1 - r) ** 2 / ((1 - r * y) * (1 - r / y))
        for n in range(1, N):
            Q = q ** n
            pre *= ((1 - Q * r) * (1 - Q / r)) ** 2 * ((1 - Q * y) * (1 - Q / y)) ** 2
            pre /= (1 - Q * r * y) * (1 - Q / (r * y)) * (1 - Q * r / y) * (1 - Q * y / r) * (1 - Q) ** 4
        return pre
    Q1 = mp.exp(-2 * pi / t); N = int(mp.ceil(75 * t / (2 * pi))) + 2
    c = lambda x: mp.cos(2 * pi * x)
    pre = 4 * t ** 2 * mp.tan(pi * e) ** 2
    for n in range(1, N):
        Q = Q1 ** n
        k = lambda x: 1 - 2 * Q * c(x) + Q * Q
        pre *= k(mp.mpf(1) / 2) ** 2 * k(e) ** 2 / (k(mp.mpf(1) / 2 + e) * k(mp.mpf(1) / 2 - e) * (1 - Q) ** 4)
    return pre

for t, e in [(0.3, 0.1), (0.9, 0.23), (1.0, 0.07), (2.2, 0.31)]:
    t, e = mp.mpf(t), mp.mpf(e)
    a, b = NS_R(t, e)
    assert abs((a - b) / G(t, e) - 1) < 1e-15, (t, e, a - b, G(t, e))
print("cylinder: NS - R oscillator traces = theta-function form")

M = 64
PH = [mp.expjpi(mp.mpf(2 * j) / M) for j in range(M)]
def coeffs(t):
    """Taylor coefficients g_0..g_4 of G in eps^2, by a contour inside the pole at |eps|=1/2."""
    r = min(mp.mpf(1) / 5, 1 / t)
    v = [G(t, r * p) for p in PH]
    return [mp.re(mp.fsum(v[j] * PH[j] ** (-2 * k) for j in range(M))) / M / r ** (2 * k) for k in range(5)]

for t in (0.2, 0.7, 1.0, 1.9, 4):
    g = coeffs(mp.mpf(t))
    assert abs(g[0]) < 1e-15 and abs(g[1] / (4 * mp.pi ** 2 * mp.mpf(t) ** 2) - 1) < 1e-14
print("order eps^2 is exactly 4 pi^2 t^2 at all t: 1/chi^4, harmonic, so the eps -> 0 limit is regular")

# ---------------------------------------------------------------- 3. moments by Gauss-Legendre on the full integrand
edges = [mp.mpf(x) for x in ("0", "0.25", "0.5", "1", "1.5", "2.5", "4", "7", "12", "25", "50", "100", "200", "400", "800", "1600")]
mp_nodes = []
DEG = 24
xs, ws = np.polynomial.legendre.leggauss(DEG)
for x0 in xs:
    x = mp.findroot(lambda z: mp.legendre(DEG, z), mp.mpf(float(x0)))
    dP = DEG * (x * mp.legendre(DEG, x) - mp.legendre(DEG - 1, x)) / (x * x - 1)
    mp_nodes.append((x, 2 / ((1 - x * x) * dP ** 2)))
GRID = []
for a, b in zip(edges[:-1], edges[1:]):
    for x, w in mp_nodes:
        t = (a + b) / 2 + (b - a) / 2 * x
        GRID.append((t, w * (b - a) / 2, coeffs(t)))

def jets(u):
    """A_k and its first four u-derivatives, k = 0..4 (A_0 = 0), from the full integrand."""
    J = [[mp.mpf(0)] * 5 for _ in range(5)]
    for t, w, g in GRID:
        base = w / t * mp.exp(-2 * mp.pi * t * u)
        if base < mp.mpf(10) ** -60:
            continue
        for k in range(1, 5):
            z = base * g[k]
            for m in range(5):
                J[k][m] += z
                z *= -2 * mp.pi * t
    return J

def jm(a, b):
    return [mp.fsum(mp.binomial(m, j) * a[j] * b[m - j] for j in range(m + 1)) for m in range(5)]
def lin(*cs):
    return [mp.fsum(c * v[m] for c, v in cs) for m in range(5)]
def expjets(A):
    A1, A2, A3, A4 = A[1:]
    s = jm(A1, A1)
    return [None, A1, lin((1, A2), (.5, s)), lin((1, A3), (1, jm(A1, A2)), (mp.mpf(1) / 6, jm(s, A1))),
            lin((1, A4), (1, jm(A1, A3)), (.5, jm(A2, A2)), (.5, jm(s, A2)), (mp.mpf(1) / 24, jm(s, s)))]

def lap2(j, u):
    """(Laplacian_6)^2 on h(u), u = chi^2: D = 4u d^2 + 12 d, D^2 = 16u^2 h'''' + 128 u h''' + 192 h''."""
    return 16 * u * u * j[4] + 128 * u * j[3] + 192 * j[2]
us = sp.symbols("u", positive=True); hh = sp.Function("h")(us)
Dl = lambda z: 4 * us * sp.diff(z, us, 2) + 12 * sp.diff(z, us)
assert sp.simplify(Dl(Dl(hh)) - 16 * us**2 * hh.diff(us, 4) - 128 * us * hh.diff(us, 3) - 192 * hh.diff(us, 2)) == 0

# eps^2 = y/pi^2 (1 - 2y/3 + 23 y^2/45 ...), y = tan^2(pi eps)
ys = sp.symbols("y"); z = sp.symbols("z", positive=True)
ser = sp.series(sp.atan(z) ** 2, z, 0, 10).removeO()
def T(j, u):
    """[T_0, T_1, T_2]: coefficients of y^n in y^-2 sum_k eps^{2k} D^2 h_k, i.e. true powers of F."""
    out = [mp.mpf(0)] * 3
    for k in (1, 2, 3, 4):
        pol = sp.Poly(sp.expand(ser ** k), z)
        L = lap2(j[k], u) / mp.pi ** (2 * k)
        for n in range(3):
            c = pol.coeff_monomial(z ** (2 * n + 4))
            out[n] += mp.mpf(c.p) / c.q * L
    return out

def light_T(u, conn):
    return [mp.mpf(light_ward_poly(n)) * u ** (-(2 * n + 6)) / mp.pi ** (2 * n + 4) / ((n + 2) if conn else 1) for n in range(3)]

def extrap(f, pts):
    """Value at u=0 of (ratio-1)/u by polynomial extrapolation, no order assumed to vanish; also the u^1 coefficient."""
    A = mp.matrix(len(pts), len(pts)); b = mp.matrix(len(pts), 1)
    for i, p in enumerate(pts):
        b[i] = f(p)
        for j in range(len(pts)):
            A[i, j] = p ** j
    s = mp.lu_solve(A, b)
    return s[0], s[1]

pts = [mp.mpf(x) for x in ("0.01", "0.0125", "0.015", "0.0175", "0.02", "0.0225", "0.025", "0.0275", "0.03", "0.035")]
J = {p: jets(p) for p in pts}
slopes = {}
for conn in (True, False):
    R = {p: [a / b for a, b in zip(T(J[p] if conn else expjets(J[p]), p), light_T(p, conn))] for p in pts}
    res = [extrap(lambda p: (R[p][n] - 1) / p, pts) for n in range(3)]
    slopes[conn] = [r[0] for r in res]
    print("connected    " if conn else "exponentiated", "S_n =", [mp.nstr(r[0], 3) for r in res], " next (chi^4) =", [mp.nstr(r[1], 8) for r in res])
    for r in res:
        assert abs(r[0]) < 1e-6
    k2, k3 = (mp.mpf(4) / 3 * mp.pi**2 / 7), (2 * mp.pi**2 * 13440 / 48384)
    want = [0, -k2 * (mp.mpf(3) / 2 if conn else 1), -k3 * (mp.mpf(4) / 3 if conn else 1)]
    for r, w in zip(res, want):
        assert abs(r[1] - w) < 1e-4
    S = slopes[conn]
    print("   5 S_0 - 7 S_1 + 3 S_2 =", mp.nstr(5 * S[0] - 7 * S[1] + 3 * S[2], 3))

# positive control: plant chi -> chi(1+a chi^2) as a plain substitution, recover -(12+4n) a
a = mp.mpf("0.3")
def planted(n):
    def f(p):
        u = p * (1 + a * p) ** 2
        return (light_T(u, False)[n] / light_T(p, False)[n] - 1) / p
    return f
for n in range(3):
    assert abs(extrap(planted(n), pts)[0] + (12 + 4 * n) * a) < 1e-4
print("positive control: planted chi^2 terms are recovered")

# ---------------------------------------------------------------- 4. sectors, ends of the t-integral, massive remainder
for t in (3, 5, 7):
    t = mp.mpf(t); e = mp.mpf("0.05")
    ns, r = NS_R(t, e)
    d1 = ns - 2 * mp.cosh(2 * mp.pi * t * e); d2 = r - 2
    # separately O(e^{-pi t}) above the light modes, so each sector's correction is analytic in chi^2
    assert abs(d1) * mp.exp(mp.pi * t) < 200 and abs(d2) * mp.exp(mp.pi * t) < 200
c2 = [mp.fsum(w / t * (g[2] - 4 * mp.pi**4 * t**4 / 3) * (-2 * mp.pi * t) ** m / mp.factorial(m) for t, w, g in GRID if t < 30) for m in range(3)]
print("massive part of the eps^4 term: c0 + c1 u + c2 u^2 =", [mp.nstr(c, 8) for c in c2])
print("first massive correction to T_0 (connected): relative", mp.nstr(c2[2] * 384 / (mp.mpf(1920) / 2), 8), "* chi^12")
for u in ("0.05", "0.3", "1", "2"):
    u = mp.mpf(u); j = jets(u)
    print("   u =", u, " T_n/T_n^light (connected) =", [mp.nstr(x / y, 6) for x, y in zip(T(j, u), light_T(u, True))])

# far away: massless closed exchange is 4 t^2 tan^2(pi eps) -> 1/chi^4, killed by D^2; the first massive level is
# 4 t^2 y * 16 sin^2(pi eps) exp(-2 pi/t), so T_0 -> int dt/t 64 t^2 exp(-2 pi/t) D^2 exp(-2 pi t u) at large u
assert sp.simplify(Dl(Dl(us ** -2))) == 0
for u in (2, 4, 6):
    u = mp.mpf(u)
    cl = mp.quad(lambda t: 64 * t * mp.exp(-2 * mp.pi / t) * lap2([mp.exp(-2 * mp.pi * t * u) * (-2 * mp.pi * t) ** m for m in range(5)], u),
                 [0, .1, .2, .4, .8, 2, 6])
    ex = T(jets(u), u)[0]
    print("   far region u =", u, " T_0 =", mp.nstr(ex, 8), " first massive closed level =", mp.nstr(cl, 8))
    assert abs(ex / cl - 1) < 0.02

# ---------------------------------------------------------------- 5. invariance of 5 S0 - 7 S1 + 3 S2
A_, C_, B_, w = sp.symbols("a c b w")
def shift(n, jac):
    X = sp.symbols("X", positive=True)
    X2 = X * (1 + A_ * X**2)
    f = X2 ** (-(12 + 4 * n)) * (1 + C_ * X**2) * (1 + B_ * X**2) ** (2 * n)
    if jac:
        f *= (1 + A_ * X**2) ** 5 * sp.diff(X2, X)
    return sp.expand(sp.series(sp.simplify(f * X ** (12 + 4 * n)), X, 0, 3).removeO().coeff(X, 2))
comb = lambda jac: sp.expand(5 * shift(0, jac) - 7 * shift(1, jac) + 3 * shift(2, jac))
assert comb(True) == C_ - 2 * B_ and comb(False) == -8 * A_ + C_ - 2 * B_
print("shift of the combination: as a d^6chi density", comb(True), "; as a bare function", comb(False),
      " [a: chi->chi(1+a chi^2), c: overall 1+c chi^2, b: F->F(1+b chi^2)]")
print("ALL CHECKS PASSED")
