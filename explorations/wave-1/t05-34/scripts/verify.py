"""Decisive checks for T05-34. Runs in well under a minute: python scripts/verify.py

Signature (-,+,+,+), p^2 = k^2 - w^2, so p^2 > 0 is spacelike. Units hbar = c = 1.
"""
import itertools
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import j1

ok = True


def check(name, passed, note=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + name + ("  " + note if note else ""))


# ---------- 1. Exact algebra: invariant quadratic forms on conserved sources ----------
def generators(metric):
    """Lie algebra preserving a diagonal 3-metric (the little group of p)."""
    g = sp.diag(*metric)
    out = []
    for i, j in itertools.combinations(range(3), 2):
        A = sp.zeros(3)
        A[i, j], A[j, i] = 1, -1
        out.append(g.inv() * A)  # g X is antisymmetric
    return out


def on_sym2(X):
    idx = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    M = sp.zeros(6)
    for c, (i, j) in enumerate(idx):
        T = sp.zeros(3)
        T[i, j] = T[j, i] = 1
        dT = X * T + T * X.T
        for r, (a, b) in enumerate(idx):
            M[r, c] = dT[a, b]
    return M


def invariant_forms(gens, n):
    s = sp.symbols(f"k0:{n*(n+1)//2}")
    K = sp.zeros(n)
    for v, (i, j) in zip(s, itertools.combinations_with_replacement(range(n), 2)):
        K[i, j] = K[j, i] = v
    eqs = [e for R in gens for e in (R.T * K + K * R)]
    A = sp.Matrix([[sp.diff(e, v) for v in s] for e in eqs])
    return [K.subs(dict(zip(s, vec))) for vec in A.nullspace()]


e = lambda i: sp.Matrix([1 if r == i else 0 for r in range(6)])
tests = {"T01": e(1), "T12": e(4)}  # traceless components
for label, metric in (("spacelike", (-1, 1, 1)), ("timelike", (1, 1, 1))):
    # coordinates orthogonal to p: (t,x,y) if p is along z, (x,y,z) if p is along t
    forms = invariant_forms([on_sym2(X) for X in generators(metric)], 6)
    tr = sp.Matrix([metric[0], 0, 0, metric[1], 0, metric[2]])
    K0 = tr * tr.T
    K2 = sp.diag(1, 2 * metric[0] * metric[1], 2 * metric[0] * metric[2], 1, 2, 1) - K0 / 3
    span = sp.Matrix([list(f) for f in forms])
    same = (len(forms) == 2 and
            sp.Matrix([list(f) for f in forms] + [list(K0), list(K2)]).rank() == span.rank())
    check(f"{label}: invariant forms are exactly c2*K2 + c0*K0", same)
    v = [sp.simplify((tests[t].T * K2 * tests[t])[0]) for t in tests]
    z = [(tests[t].T * K0 * tests[t])[0] for t in tests]
    if label == "spacelike":
        check("spacelike: T01 gives -2 c2 and T12 gives +2 c2, so positivity forces c2 = 0",
              v == [-2, 2] and z == [0, 0], f"values {v}")
    else:
        check("timelike (planted success): K2 is positive, so real wave noise is allowed",
              all(x >= 0 for x in K2.eigenvals()), f"eigenvalues {K2.eigenvals()}")
    V = invariant_forms(generators(metric), 3)
    check(f"{label}: one invariant form on conserved currents, "
          + ("indefinite" if metric[0] < 0 else "definite"),
          len(V) == 1 and (V[0].is_diagonal()) and
          ((V[0][0, 0] * V[0][1, 1] < 0) == (metric[0] < 0)))

# ---------- 2. Independent numerical check: finite boosts, no generators, no projectors ----------
rng = np.random.default_rng(1)
pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def element(kind):
    """A random finite transformation fixing p: rotation-boost products for each case."""
    from scipy.linalg import expm
    g = np.diag(kind).astype(float)
    A = rng.normal(size=(3, 3))
    return expm(np.linalg.inv(g) @ (A - A.T) * 0.4)


def lift(L):
    R = np.zeros((6, 6))
    for c, (i, j) in enumerate(pairs):
        T = np.zeros((3, 3)); T[i, j] = T[j, i] = 1
        B = L @ T @ L.T
        R[:, c] = [B[q] for q in pairs]
    return R


def positive_rays(kind):
    sym = []
    for i in range(6):
        for j in range(i, 6):
            E = np.zeros((6, 6)); E[i, j] = E[j, i] = 1
            sym.append(E)
    rows = []
    for _ in range(3):
        R = lift(element(kind))
        rows.append(np.array([(R.T @ E @ R - E).ravel() for E in sym]).T)
    u, sv, vt = np.linalg.svd(np.vstack(rows))
    basis = [sum(c * E for c, E in zip(v, sym)) for v in vt[sv < 1e-9]]
    # scan the whole circle of combinations and keep the positive ones
    keep, angles = [], np.linspace(0, 2 * np.pi, 200001)
    B0, B1 = basis
    W = rng.normal(size=(400, 6))
    q0, q1 = np.einsum("ai,ij,aj->a", W, B0, W), np.einsum("ai,ij,aj->a", W, B1, W)
    c, s = np.cos(angles), np.sin(angles)
    lo = np.full_like(angles, np.inf)
    for x, y in zip(q0, q1):
        lo = np.minimum(lo, c * x + s * y)
    return len(basis), np.mean(lo >= 0)


for kind, name in (((-1, 1, 1), "spacelike"), ((1, 1, 1), "timelike")):
    dim, frac = positive_rays(kind)
    if name == "spacelike":
        check("finite boosts, spacelike: positive forms fill no open set of the 2-dim family",
              dim == 2 and frac < 1e-3, f"fraction {frac:.5f}")
    else:
        check("finite rotations, timelike (planted success): they do",
              dim == 2 and frac > 0.05, f"fraction {frac:.3f}")

# ---------- 2b. The polynomial spin-2 operator (Corollary A1) and the spanning step (Theorem A4) ----------
q = sp.Matrix(sp.symbols("w kx ky kz"))
eta = sp.diag(-1, 1, 1, 1)
ql = eta * q
q2 = (q.T * ql)[0]
S = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"s{min(i, j)}{max(i, j)}"))
A4 = q2 * sp.eye(4) - q * ql.T
b4 = A4 * S * A4.T  # a general conserved source, polynomial in p
Y = q2 * b4 - (q2 * eta - q * q.T) * (eta * b4).trace() / 3
check("p^2 b - (1/3)(p^2 eta - pp) tr b is conserved and traceless for every conserved b",
      sp.expand(b4 * ql) == sp.zeros(4, 1) and sp.expand(Y * ql) == sp.zeros(4, 1)
      and sp.expand((eta * Y).trace()) == 0)


def orbit_rank(kind, v, n=40):
    vecs = np.array([lift(element(kind)) @ v for _ in range(n)])
    sv = np.linalg.svd(vecs, compute_uv=False)
    return int((sv > 1e-8 * sv[0]).sum())


g3 = np.array([-1.0, 0, 0, 1, 0, 1])  # diagonal metric in the (00,01,02,11,12,22) basis
ranks = []
for _ in range(20):
    v = rng.normal(size=6)
    tl = v - g3 * (g3 @ v) / 3  # traceless part
    ranks.append((orbit_rank((-1, 1, 1), v), orbit_rank((-1, 1, 1), tl)))
check("boosts of one source span all 6 components, or all 5 if it is traceless",
      set(ranks) == {(6, 5)}, str(set(ranks)))
check("planted: a pure-trace source spans only 1", orbit_rank((-1, 1, 1), g3) == 1)

# ---------- 3. A spinning ring against a published covariant kernel ----------
# Hirotani-Matsumura 2603.29230 eq (34): D(p) = D0 (P P + P P - 2/3 P P), constant D0 > 0.
# Ring radius R, Gaussian thickness s, difference of mass currents dT_0phi only (static).
# D(dT,dT) = D0 int d^3k/(2pi)^3 [2 dT.dT - (2/3)(tr dT)^2] = -4 D0 int |dT_0i|^2.


def ring_exponent(R=1.0, s=0.2, sign_time=-1):
    # |J(k)|^2 = (2 pi R j1(kperp R))^2 exp(-k^2 s^2)
    f = lambda q: q * (2 * np.pi * R * j1(q * R)) ** 2 * np.exp(-(q * s) ** 2)
    I = quad(f, 0, 12 / s, limit=400)[0] * np.sqrt(np.pi) / s / (2 * np.pi) ** 2
    return 0.5 * (4 * sign_time) * I


g = ring_exponent()
check("published covariant spin-2 kernel makes a spin-left/spin-right ring GAIN coherence",
      g < 0, f"decoherence exponent {g:.3f} D0 per unit time (must be >= 0)")

# ---------- 4. The scalar sector: heating of a particle at rest ----------
# On shell, Q^2 = 2 m w and k = sqrt(w^2 + 2 m w). Power ~ int dw k w N(Q^2), up to a constant.
m = 1.0


def power(N, wmax):
    pts = np.concatenate([[0], np.logspace(-8, np.log10(wmax), 60)])
    h = lambda w: np.sqrt(w * w + 2 * m * w) * w * N(2 * m * w)
    return sum(quad(h, a, b, limit=200)[0] for a, b in zip(pts[:-1], pts[1:]))


def slope(N):
    a, b = power(N, 1e4), power(N, 1e6)
    return np.log(b / a) / np.log(100)


check("planted divergence: white noise", abs(slope(lambda z: 1.0) - 3) < 0.02)
check("planted divergence: Newton's 1/Q^2 at every scale",
      abs(slope(lambda z: 1 / z) - 2) < 0.02, "grows like cut-off squared")

# Example A: exact 1/r at long range. F = f/z, D = d0|f|, source noise S = 1/(4D), M = |F|^2 S.
mu2, n, d0 = 1.0, 12, 1.0


def fA(z):
    return ((1 + np.sqrt(1 + np.asarray(z, dtype=complex) / mu2)) / 2) ** (-n)


FA = lambda z: fA(z) / z
DA = lambda z: d0 * np.abs(fA(z))
MA = lambda z: np.abs(FA(z)) ** 2 / (4 * DA(z))
pA = [power(lambda z: float(DA(z) + MA(z)), w) for w in (1e3, 1e5, 1e7)]
check("Example A: heating converges", abs(pA[2] / pA[1] - 1) < 1e-6, f"power {pA[2]:.6f}")

# Example B: also stationary, and dark in the vacuum if all matter has mass >= m.
a, b = 1.0, 1e-6
cd = [1.2, 1.5, 1.8, 2.1, 2.4, 2.7, 3.0, 3.3]  # every branch point below 4 m^2 = 4


def FB(z):
    z = np.asarray(z, dtype=complex)
    out = np.sqrt(z / a + 1) / (np.sqrt(z) * np.sqrt(z + b))
    for c in cd:
        out = out / np.sqrt(1 + z / c)
    return out


NB = lambda z: np.abs(FB(z))  # M = D = |F|/2, so 4MD = |F|^2
pB = [power(lambda z: float(NB(z)), w) for w in (1e3, 1e5, 1e7)]
check("Example B: heating converges", abs(pB[2] / pB[1] - 1) < 1e-6, f"power {pB[2]:.6f}")

# second method: tanh-sinh style substitution with mpmath
import mpmath as mp
mp.mp.dps = 20


def fAmp(z):
    return ((1 + mp.sqrt(1 + z / mu2)) / 2) ** (-n)


hA = lambda w: mp.sqrt(w * w + 2 * w) * w * (d0 * fAmp(2 * w) + fAmp(2 * w) / (4 * d0 * (2 * w) ** 2))
alt = mp.quad(hA, [0, 0.01, 1, 10, 100, mp.inf])
check("Example A: second integrator agrees", abs(alt / pA[2] - 1) < 1e-5, f"{float(alt):.6f}")

# trade-off, over spacelike and timelike momenta
zz = np.concatenate([np.logspace(-6, 6, 400), -np.logspace(-6, 6, 400) - 0j])
zz = zz - 1j * 1e-13 * np.abs(zz)  # retarded side for w > 0: z = k^2 - (w + i0)^2
check("Example A: 4 M D >= |F|^2 with M, D >= 0",
      np.all(4 * MA(zz) * DA(zz) >= np.abs(FA(zz)) ** 2 * (1 - 1e-12)))

# vacuum absorption rate N - Im F for timelike p above the pair threshold
s = np.logspace(np.log10(4.0001), 6, 500)
Fv = FB(-s - 1j * 1e-13 * s)
check("Example B: vacuum pair production vanishes at lowest order",
      np.max(np.abs(np.abs(Fv) - Fv.imag) / np.abs(Fv)) < 1e-9)
# planted: below the threshold the same rate isn't zero
Fm = FB(-0.5 - 1j * 1e-13)
check("planted: the same test sees a non-zero rate at s = 0.5", abs(Fm) - Fm.imag > 0.1)

# causality: response at fixed k must vanish for t < 0 and be independent of the contour shift


def G_t(F, k, t, eps):
    h = lambda w: (F(k * k - (w + 1j * eps) ** 2) * np.exp(-1j * (w + 1j * eps) * t)).real
    pts = np.concatenate([np.linspace(0, 40, 81), [80, 200, 1000]])
    return sum(quad(h, x, y, limit=200)[0] for x, y in zip(pts[:-1], pts[1:])) / np.pi


for nm, F in (("A", FA), ("B", FB)):
    early = max(abs(G_t(F, 1.3, t, 0.3)) for t in (-1.0, -5.0))
    late = [G_t(F, 1.3, 6.0, ep) for ep in (0.3, 0.6)]
    check(f"Example {nm}: no response before the kick", early < 1e-8 and abs(late[0]) > 1e-2
          and abs(late[0] - late[1]) < 1e-6, f"before {early:.1e}, after {late[0]:.3f}")


# static force law: V(r) * (-4 pi r) should be 1
def ratio(F, r):
    # (2/pi) int dk sin(kr) k F(k^2), with a contour rotation k -> i kappa + cut handled by mpmath
    h = lambda k: k * F(mp.mpf(k) ** 2)
    return 2 / mp.pi * mp.quadosc(lambda k: mp.sin(k * r) * h(k), [0, mp.inf], omega=r)


FAmp = lambda z: fAmp(z) / z


def FBmp(z):
    out = mp.sqrt(z / a + 1) / mp.sqrt(z * (z + b))
    for c in cd:
        out /= mp.sqrt(1 + z / c)
    return out


rA = [float(ratio(FAmp, r)) for r in (10, 30)]
rB = [float(ratio(FBmp, r)) for r in (20, 60)]
check("Example A: force law is 1/r at long range", max(abs(x - 1) for x in rA) < 1e-3, str(rA))
check("Example B: force law is close to 1/r inside its window",
      max(abs(x - 1) for x in rB) < 0.06, str(rB))

check("planted: Example B is not 1/r beyond its window", float(ratio(FBmp, 2e4)) < 0.1)

# ---------- 5. Size of the scalar heating quoted in LOG.md, section 7 ----------
# Slow limit, N = |F| with F = 4 pi G m^2 f/k^2: P/mass = (hbar G/pi) int k^2 f(k) dk, f from Example A.
J = quad(lambda x: x * x * float(fA(x * x).real), 0, np.inf)[0]
heat = [1.054571817e-34 * 6.6743e-11 / np.pi * J / L ** 3 for L in (50e-6, 1e-12)]
check("scalar heating: 2.6e-33 W/kg at 50 micrometres, 3.2e-10 W/kg at 1 picometre",
      abs(heat[0] / 2.6e-33 - 1) < 0.03 and abs(heat[1] / 3.2e-10 - 1) < 0.03,
      f"{heat[0]:.2e}, {heat[1]:.2e}")

print("\nALL CHECKS PASSED" if ok else "\nSOMETHING FAILED")
raise SystemExit(0 if ok else 1)
