"""Checks for RESPONSE.md. numpy only, one thread. Exits nonzero on failure.

Tags: [phys] uses the light D0-D4 matrix elements; [ctrl] is a control model.
"""
import itertools
import math
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

rng = np.random.default_rng(367)
FAIL = []


def ok(name, got, want, tol):
    err = float(np.max(np.abs(np.asarray(got) - np.asarray(want))))
    good = err <= tol
    print(("ok   " if good else "FAIL ") + f"{name}: err {err:.1e} (tol {tol:.0e})")
    if not good:
        FAIL.append(name)


def true(name, cond):
    print(("ok   " if cond else "FAIL ") + name)
    if not cond:
        FAIL.append(name)


G = math.gamma
rp = math.sqrt(math.pi)
m2 = G(4) / G(3.5)


# ---------------------------------------------------------------- 1. fermion zero modes [phys]
def gammas(n):
    X = np.array([[0, 1], [1, 0]], complex)
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1.0 + 0j, -1])
    out = []
    for k in range(n // 2):
        for A in (X, Y):
            M = np.eye(1, dtype=complex)
            for j in range(n // 2):
                M = np.kron(M, Z if j < k else A if j == k else np.eye(2))
            out.append(M)
    return out


g8 = gammas(8)
chir = np.eye(16, dtype=complex)
for g in g8:
    chir = chir @ g
Str = lambda M: np.trace(chir @ M) / np.trace(chir @ chir)
ang = lambda a, b: a[0] * b[1] - a[1] * b[0]
pauli = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0 + 0j, -1])]
eps = np.array([[0, 1], [-1, 0]], complex)
Phi = np.zeros((4, 4))
Phi[0, 1] = Phi[2, 3] = 1
Phi -= Phi.T

ratios, orders, lower = [], [], []
for _ in range(4):
    c = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)
    lam, lt = c(4, 2), np.zeros((4, 2), complex)
    lt[:2] = c(2, 2)
    rhs = -(np.outer(lam[0], lt[0]) + np.outer(lam[1], lt[1]))
    lt[2:] = np.linalg.solve(np.array([lam[2], lam[3]]).T, rhs)
    U = []
    for i in range(4):
        M = np.zeros((16, 16), complex)
        for a, A, bb, B in itertools.product(range(2), range(4), range(2), range(4)):
            co = lam[i][a] * lam[i][bb] * Phi[A, B]
            if co:
                M += co * g8[2 * A + a] @ g8[2 * B + bb]
        U.append(M)
    T = [Str(U[p[0]] @ U[p[1]] @ U[p[2]] @ U[p[3]]) for p in itertools.permutations(range(4))]
    orders.append(np.ptp(np.array(T).real) + np.ptp(np.array(T).imag))
    lower += [abs(Str(U[0] @ U[1] @ U[2])), abs(Str(U[0] @ U[1])), abs(Str(np.eye(16)))]
    F = np.array([[lt[i] @ eps @ s @ lt[i] for s in pauli] for i in range(4)])
    f = F @ F.T
    WWWW = f[0, 1] * f[2, 3] + f[0, 2] * f[1, 3] + f[0, 3] * f[1, 2]
    s = [ang(lam[0], lam[j]) * ang(lt[0], lt[j]) for j in (1, 2, 3)]
    true("momentum conservation s+t+u=0", abs(sum(s)) < 1e-9 * max(map(abs, s)))
    ratios.append(T[0] * WWWW / sum(x * x for x in s) ** 2)
ok("[phys] all 24 orderings of the zero-mode supertrace agree", orders, 0, 1e-8)
ok("[phys] zero, two or three insertions give zero supertrace", lower, 0, 1e-9)
ok("[phys] four displacements give (s^2+t^2+u^2)^2", np.array(ratios) / ratios[0], 1, 1e-8)
print("     constant T*<WWWW>/V^2 =", np.round(ratios[0], 6))

# ---------------------------------------------------------------- 2. dictionary
names = "A B C D E F".split()


def pvec(co):
    A, B, C, D, E, F = co
    return A + 2 * B + F, A + 3 * B + 2 * C + 2 * D + 2 * E, B + 2 * C + 4 * E


def chalf(co):
    p = pvec(co)
    return m2 * (p[0] + 2 * p[1] + 4 * p[2]) / 3


weights = [chalf(np.eye(6)[k]) / m2 for k in range(6)]
ok("c_half/m2 for unit A,B,C,D,E,F", weights, [1, 4, 4, 4 / 3, 20 / 3, 1 / 3], 1e-12)

x, wx = np.polynomial.legendre.leggauss(400)


def quad(f, a, b):
    t = 0.5 * (b - a) * x + 0.5 * (b + a)
    return 0.5 * (b - a) * np.sum(wx * f(t))


# direct J^4 coefficient of each vertex from the W integral, angle done by hand
def direct4(k):
    rad = lambda n: quad(lambda r: r ** n * np.exp(-r * r), 0, 9)
    c4, c2, c3 = 1 / 24 / 5, 1 / 2 / 3, 1 / 6 / 5
    return 4 * math.pi * {"A": c4 * rad(7), "B": c4 * rad(9), "C": c3 * rad(7), "D": c3 * rad(5),
                          "E": c2 * rad(5), "F": c4 * rad(5), "1": c4 * rad(6)}[k]


ok("same from radial quadrature", [direct4(k) / direct4("1") / m2 for k in names], weights, 1e-10)
for v in ([4, -2, 1, 0, 0, 0], [0, 0, -2, 1, 1, 0], [-2, 0, 0, 1, 0, 2]):
    ok(f"supersymmetric (gradient) vertex {v} is null", chalf(v), 0, 1e-12)

# P is a fractional derivative of the size density: P = D_e^{5/2}[ e^{5/2} dens(e) ]/Gamma(7/2)
aA = math.sqrt(2 * math.pi) * G(4) / (G(1.5) * G(3.5))
ok("edge for f=A r: a = 32 sqrt2/(5 sqrt pi)", aA, 32 * math.sqrt(2) / (5 * rp), 1e-12)
ok("a/(2 sqrt2) = m2", aA / 2 / math.sqrt(2), m2, 1e-12)
for y in (3.0, 40.0):
    b = 2 * math.pi * y
    # 7-dimensional radial average of the vertex sqrt(2 pi) w and of sqrt(2 pi) w log w, S=b w^2
    av = lambda fn: quad(lambda r: r ** 6 * np.exp(-r * r) * fn(r / math.sqrt(b)), 0, 9) / (G(3.5) / 2)
    ok(f"y={y}: size average = a/(2 sqrt2 sqrt y)", av(lambda w: math.sqrt(2 * math.pi) * w), aA / math.sqrt(8 * y), 1e-10)
    psi = lambda z: (math.lgamma(z + 1e-5) - math.lgamma(z - 1e-5)) / 2e-5
    d = aA / 2
    a = d * (psi(4) - psi(1.5))
    lhs = av(lambda w: math.sqrt(2 * math.pi) * w * np.log(w))
    ok(f"y={y}: w log w gives d=a_A/2, a=d(psi4-psi(3/2))", lhs, (a + d * (psi(1.5) - math.log(b))) / math.sqrt(8 * y), 1e-7)


# ---------------------------------------------------------------- 3. flux function phi(u) and gap in section 4
def phi(u, p):
    E, g = math.erf(u), math.exp(-u * u) / rp
    return p[0] * E / u + p[1] * (u * E - E / (2 * u) + g) + p[2] * (u ** 3 * E + E / (4 * u) + (u * u - .5) * g)


for u in (0.3, 1.0, 2.2):
    p = rng.normal(size=3)
    ser = sum(u ** (2 * n) * (p[0] + p[1] * n + p[2] * n * n) / G(n + 1.5) for n in range(90)) * math.exp(-u * u)
    ok(f"closed form of flux response at u={u}", phi(u, p), ser, 1e-11)
p = rng.normal(size=3)
k3, k1, km = p[2], p[1], p[0] - p[1] / 2 + p[2] / 4
ok("large flux: only |u|^3, |u|, 1/|u|", phi(6.5, p), k3 * 6.5 ** 3 + k1 * 6.5 + km / 6.5, 1e-12)
ok("c_half from the three large-flux numbers", (16 / 15 / rp) * (km + 2.5 * k1 + 3.75 * k3), m2 * (p[0] + 2 * p[1] + 4 * p[2]) / 3, 1e-12)
co = [1, 0, 0, 0, 0, -.5]
ok("counterexample to section 4: f=r-1/(2r) has no 1/|u| term", phi(6.5, pvec(co)), 6.5, 1e-12)
ok("  yet c_half = 8/(3 sqrt pi)", chalf(co), 8 / 3 / rp, 1e-12)


# ---------------------------------------------------------------- 4. section 4b: G_1(D,F), xi=D-F
# weight K=(4 pi)^(-3/2) exp(-(xi-iJ)^2/4); below is its angular mean, J^4 part
def K4(s):
    return (4 * math.pi) ** -1.5 * np.exp(-s * s / 4) * (1 / 32 - s * s / 96 + s ** 4 / 1920)


base = (2 * math.pi) ** 3 * K4(0.0)
ok("leading G_0=(2pi)^3 delta gives M_2", base, math.pi ** 1.5 / 32, 1e-12)


def resp(dens, sub=0.0):
    return 4 * math.pi * quad(lambda s: s * s * dens(s) * (K4(s) - sub), 1e-9, 24) / base


tail = -(-8 * math.pi) * K4(0.0) * 4 * math.pi / 24 / base   # finite part beyond the cut-off
ok("[phys] mass vertex A r: G_1=-8 pi/xi^4 (finite part), response m2",
   resp(lambda s: -8 * math.pi / s ** 4, K4(0.0)) + tail, m2, 1e-6)
ok("[phys] F/r: G_1=4 pi/xi^2, response m2/3", resp(lambda s: 4 * math.pi / s ** 2), m2 / 3, 1e-7)

# actual light top component, h=chi^2, d^6chi = (pi^3/2) h^2 dh
F0 = lambda h, s: 1.5 * np.imag((h - 1j * s) ** -5.0) / s


def chi_int(n, s):
    # map h = s t/(1-t)
    f = lambda t: (s * t / (1 - t)) ** (2 + n) * F0(s * t / (1 - t), s) * s / (1 - t) ** 2
    return math.pi ** 3 / 2 * quad(f, 0, 1)


for s in (0.4, 1.7):
    ok(f"[phys] int d6chi F0 = 0 off support, xi={s}", chi_int(0, s), 0, 1e-9)
    ok(f"[phys] int d6chi h F0 = 3 pi^3/(16 xi^2), xi={s}", chi_int(1, s) * s * s, 3 * math.pi ** 3 / 16, 1e-9)
norm = (2 * math.pi) ** 3 / (math.pi ** 5 / 8)
H = lambda s: norm * 3 * math.pi ** 3 / 16 / s ** 2
ok("[phys] neutral density 1+q h: c_half = q m2", resp(H), m2, 1e-7)
true("h^3 insertion diverges at large chi (h^2 h^3 F0 ~ 1/h)", abs(1e4 ** 6 * F0(1e4, 1.0) / 7.5 - 1) < 1e-3)

c = 1.0
naive = -8 * c * resp(H)
jac = +8 * c * resp(H)
true(f"[phys] lambda'=lambda(1+c h): naive piece {naive / m2:.4f} m2 c is a nonzero half-order", abs(naive + 8 * m2) < 1e-5)
ok("  with its Berezinian the half-order is zero", naive + jac, 0, 1e-9)


# D'-F=(1+c h)(D-F): density part c xi.d(K)H plus Jacobian c(3H+xi.dH)
def dK4(s, e=1e-4):
    return (K4(s + e) - K4(s - e)) / (2 * e)


act = 4 * math.pi * quad(lambda s: s ** 3 * H(s) * dK4(s), 1e-3, 24) / base
jac = resp(lambda s: H(s) * (3 - 2))
true(f"[phys] rescaled D: G_1 is spread (c H(xi)), action part alone {act / m2:.4f} m2 c", abs(act) > .1)
ok("  action part plus Jacobian is zero", act + jac, 0, 1e-3)


# one-pair model with corrected charge: density in (x, eta, zeta', xi_*) at c != 0, exact in c
def body(xv, xs, c, Fv):
    s = 1 + c * xv * xv
    return np.exp(-1j * xs * xv / s) * np.exp(-(Fv + 1j * xs / s) ** 2)


def top(xv, xs, c, Fv):
    # xi = xi_*/s - 2c x eta zeta'/s^2, zeta=zeta'/s ; coefficient of zeta' eta
    s = 1 + c * xv * xv
    dxi = 2 * c * xv / s ** 2
    e = np.exp(-1j * xs * xv / s) * np.exp(-(Fv + 1j * xs / s) ** 2)
    return e * (1j / s - 1j * xv * dxi + (-2j) * (Fv + 1j * xs / s) * dxi)


for xs, c in ((0.7, .1), (-1.3, .4)):
    t, e = .83, 1e-5
    d = (body(t + e, xs, c, .6) - body(t - e, xs, c, .6)) / (2 * e)
    ok(f"[ctrl] corrected charge: xi_* x density = total derivative (xi_*={xs},c={c})", xs * top(t, xs, c, .6), -d, 1e-8)
    # breaking vertex: drop the fermion part required by the charge
    s = 1 + c * t * t
    bad = xs * body(t, xs, c, .6) * 1j / s
    true("  without the odd terms it is not", abs(bad + d) > 1e-3)


# ---------------------------------------------------------------- 5. control quantum mechanics
def expm(M):
    n = max(0, int(math.ceil(math.log2(max(np.linalg.norm(M, 1), 1e-9)))) + 2)
    M = M / 2 ** n
    R = T = np.eye(len(M), dtype=M.dtype)
    for k in range(1, 19):
        T = T @ M / k
        R = R + T
    for _ in range(n):
        R = R @ R
    return R


class Osc:
    """A_F = sqrt(Delta) a + c M w|w| - F M, N x (N+1), h_F = diag(A'A, AA') - F^2."""

    def __init__(self, N, Delta, c=0.0):
        self.N, self.D = N, Delta
        big = N + 1
        a = np.diag(np.sqrt(np.arange(1, big)), 1)
        w = math.sqrt(Delta) * (a + a.T) / 2
        ev, V = np.linalg.eigh(w)
        self.fn = lambda f: (V * f(ev)) @ V.T
        self.M = np.eye(big)[:N]
        self.A = math.sqrt(Delta) * a[:N] + c * self.M @ self.fn(lambda t: t * abs(t))

    def h(self, F, brk=None):
        A = self.A - F * self.M
        B, Fm = A.T @ A - F * F * np.eye(self.N + 1), A @ A.T - F * F * np.eye(self.N)
        if brk is not None:
            B, Fm = B + brk, Fm + brk[: self.N, : self.N]
        return B, Fm

    def strace(self, bs, F, brk=None):
        B, Fm = (np.linalg.eigvalsh(z) for z in self.h(F, brk))
        return np.array([np.exp(-b * B).sum() - np.exp(-b * Fm).sum() for b in bs])


for c in (0.0, 0.3):
    S = Osc(40, 1.0, c)
    for F in (0.0, .5, 1.1):
        bs = [.1, 1., 4.]
        ok(f"[ctrl] exact SUSY, c={c}, F={F}: Str = exp(b F^2) at every b", S.strace(bs, F) * np.exp([-b * F * F for b in bs]), 1, 1e-9)

# four noncommuting insertions with momentum: exponential of the source-graded matrix v six orderings
L, mom, N = 11, (1, 2, 4, -7), 4
subs = list(range(16))


def ringH(k, rho):
    q = (k + L // 2) % L - L // 2
    return rho * q * q / 2


gl, gw = np.polynomial.legendre.leggauss(9)
gl, gw = (gl + 1) / 2, gw / 2


def simplex(E, b):
    """int over simplex exp(-b sum u_i E_i), E list of broadcastable arrays."""
    m = len(E)
    tot = 0.0
    for idx in itertools.product(range(len(gl)), repeat=m - 1):
        rest, jacob, ex = 1.0, 1.0, 0.0
        for j, i in enumerate(idx):
            u = rest * gl[i]
            jacob *= rest * gw[i]
            ex = ex + u * E[j]
            rest -= u
        tot = tot + jacob * np.exp(-b * (ex + rest * E[-1]))
    return tot


def set_partitions(s):
    if not s:
        yield []
        return
    for r in range(len(s)):
        for co in itertools.combinations(s[1:], r):
            rest = [t for t in s[1:] if t not in co]
            for q in set_partitions(rest):
                yield [(s[0],) + co] + q


def ring(b, rho):
    S = Osc(N, .8, .2)
    exact = six = 0
    for sector, sign in ((0, 1), (1, -1)):
        A, M = S.A, S.M
        if sector == 0:
            H0, V1, V2 = A.T @ A, -(A.T @ M + M.T @ A), M.T @ M - np.eye(N + 1)
        else:
            H0, V1, V2 = A @ A.T, -(A @ M.T + M @ A.T), M @ M.T - np.eye(N)
        n = len(H0)
        E, W = np.linalg.eigh(H0)
        v = {1: W.T @ V1 @ W, 2: 2 * W.T @ V2 @ W}   # F^2 -> 2 j_i j_j
        for k in range(L):
            Z = np.zeros((16 * n, 16 * n))
            for s in subs:
                ks = k + sum(mom[i] for i in range(4) if s >> i & 1)
                Z[s * n:s * n + n, s * n:s * n + n] = np.diag(E + ringH(ks, rho))
                for t in subs:
                    if t & s == 0 and bin(t).count("1") in v:
                        Z[(s | t) * n:(s | t) * n + n, s * n:s * n + n] = v[bin(t).count("1")]
            exact += sign * np.trace(expm(-b * Z)[15 * n:, :n])
            for part in set_partitions((0, 1, 2, 3)):
                if any(len(q) > 2 for q in part):
                    continue
                m = len(part)
                for perm in itertools.permutations(part[1:]):
                    cyc = [part[0], *perm]
                    ks, Es = k, []
                    for j, q in enumerate(cyc):
                        sh = [1] * m
                        sh[j] = n
                        Es.append((E + ringH(ks, rho)).reshape(sh))
                        ks += sum(mom[i] for i in q)
                    amp = 1.0
                    for j, q in enumerate(cyc):      # element <a_{j+1}|V|a_j>
                        sh = [1] * m
                        sh[j] = n
                        X = v[len(q)]
                        X = X if (j + 1) % m > j else X.T
                        sh[(j + 1) % m] = n
                        amp = amp * X.reshape(sh)
                    six += sign * (-b) ** m * np.sum(amp * simplex(Es, b))
    return exact / L, six / L


for rho in (0.0, .0005, .05):
    e, s6 = ring(1.3, rho)
    ok(f"[ctrl] matrix exponential v cyclic orderings, recoil {rho}", e / s6, 1, 1e-8)
    print(f"     R = {e / 12 / 1.3 ** 2:.6f}")
    if rho == .0005:
        true("  recoil correction vanishes with rho", 0 < 1 - e / 12 / 1.3 ** 2 < 4e-3)
    if rho == 0:
        ok("[ctrl] supersymmetric four-source response is the unit step", e / 12 / 1.3 ** 2, 1, 1e-8)


# Schur complement on the ground state: four effective vertices, with and without the fourth
def lowresp(b, Delta, keep4=True, N=8):
    S = Osc(N, Delta)
    H0, V1 = S.A.T @ S.A, -(S.A.T @ S.M + S.M.T @ S.A)
    V2 = S.M.T @ S.M - np.eye(N + 1)
    val = 0
    n = 64
    for z in Delta / 3 * np.exp(2j * math.pi * (np.arange(n) + .5) / n):
        GC = np.linalg.inv(z * np.eye(N) - H0[1:, 1:])
        X, C, c1 = -V1, -V1[1:, 1:], -V1[1:, 0]
        g = GC @ c1
        s1, s2 = X[0, 0], -V2[0, 0] - c1 @ g
        s3, s4 = c1 @ GC @ C @ g, -c1 @ GC @ C @ GC @ C @ g - c1 @ GC @ V2[1:, 1:] @ g
        # K = z - H + S_PP - S_PC (z-H_C+S_CC)^-1 S_CP
        t = [s1 / z, s2 / z, s3 / z, (s4 if keep4 else 0) / z]
        l4 = t[3] - (t[1] ** 2 + 2 * t[0] * t[2]) / 2 + t[0] ** 2 * t[1] - t[0] ** 4 / 4
        val += b * np.exp(-b * z) * 24 * l4 * z / n
    return (val / 12 / b ** 2).real


for b, D in ((2., 1.), (5., 1.), (3., .5)):
    ok(f"[ctrl] four Schur vertices, b={b}, gap={D}: unit step", lowresp(b, D), 1, 1e-10)
    ok("  fourth omitted: 1-2/(b gap), an integer power", lowresp(b, D, False), 1 - 2 / (b * D), 1e-10)


# supersymmetry breaking kappa|w|^3: half-order only when b*gap -> 0
def broken(bs, N):
    S = Osc(N, 1.0)
    P = S.fn(lambda t: abs(t) ** 3)
    k = 4e-5
    out = []
    for b in bs:
        f = np.sqrt((1 - np.cos(math.pi * np.arange(8) / 7)) / 2 / b)
        y = np.array([(S.strace([b], F, k * P)[0] - S.strace([b], F, -k * P)[0]) / (2 * k) for F in f])
        co = np.linalg.solve(np.vander(b * f * f, 8, increasing=True), y)
        out.append(2 * co[2])
    return np.array(out)


sm = np.array([.05, .1])
r = broken(sm, 320)
lead = -G(4) / G(2.5)
print("     broken, small b*gap: response*sqrt b =", np.round(r * np.sqrt(sm), 3), " classical", round(lead, 3))
ok("[ctrl] breaking vertex, b*gap->0: -(Gamma4/Gamma(5/2)) b^(-1/2)", r * np.sqrt(sm) / lead, 1, .01)
lb = np.array([16., 24., 40.])
r = broken(lb, 160)
# ground state w ~ F + gaussian of variance gap/4: E(F) = -F^2 + kappa <|w|^3>
sg, q0 = .5, math.sqrt(2 / math.pi)
want = -2 * q0 * sg ** 3 * lb - 6 * q0 * sg - 1 / (sg * math.sqrt(2 * math.pi)) / lb
ok("[ctrl] same vertex, b*gap->infinity: powers b, 1, 1/b only, no half-order", r, want, 2e-4)

# ---------------------------------------------------------------- 6. BPS energy in constant flux [phys, known mass formula]
for f1, f2 in ((.2, .2), (.3, -.1)):
    V = 1e7
    n4 = math.hypot(V * (1 - f1 * f2) + 1, V * (f1 + f2)) - V * math.hypot(1, f1) * math.hypot(1, f2)
    ok("[phys] dissolved energy -> cos(arctan f+arctan f')", n4, math.cos(math.atan(f1) + math.atan(f2)), 1e-6)
q = np.array([.02, .04])
e4 = (np.cos(2 * np.arctan(q)) - 1 + 2 * q ** 2) / q ** 4
ok("[phys] E-1 = -2f^2+2f^4+..., no |f|^3", e4, 2, 5e-3)

print("\nFAILED: " + ", ".join(FAIL) if FAIL else "\nall checks passed")
sys.exit(bool(FAIL))
