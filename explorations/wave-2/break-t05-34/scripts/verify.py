"""Checks for the attack on T05-34. Run: python scripts/verify.py (about 20 seconds)

1 Tool check: Widom's formula for Toeplitz determinants on an arc.
2 Kill test K1: can a later source undo the decoherence of an earlier one?
3 Kill test K2: light bending from a metric made of a trace-sourced scalar.
4 Kill test K3: covariant spin-2 noise that uses the matter's own rest frame.
  This tests the boost symmetry of the noise and a toy coherence table, not the whole theory.
5 The symmetry step, redone from scratch at spacelike and timelike momentum.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import quad

bad = []


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + info if info else ""))
    if not ok:
        bad.append(name)


# ---------- noise spectrum on the circle: floor e for |theta| < a, 1 outside ----------
def symbol(j, a, e):
    if j == 0:
        return 1 - (1 - e) * a / mp.pi
    return -(1 - e) * mp.sin(j * a) / (mp.pi * j)


def ldl_schur(n, a, e, early):
    """Smallest decoherence of a unit early pulse on `early` steps, when it may be
    followed by any correction on the next n steps. Returns the values for every
    shorter correction as well."""
    m = len(early)
    N = m + n
    c = [symbol(j, a, e) for j in range(N)]
    # Eliminate the later steps one at a time. The first is the one next to the pulse.
    A = [[c[abs(i - j)] for j in range(m)] for i in range(m)]
    base = sum(early[i] * A[i][j] * early[j] for i in range(m) for j in range(m))
    # cholesky of the later block, and v = (coupling of the pulse to the later steps)
    v = [sum(early[i] * c[m + k - i] for i in range(m)) for k in range(n)]
    L, y, left, out = [], [], base, [base]
    for k in range(n):
        row = []
        for j in range(k):
            s = c[k - j] - mp.fdot(row[:j], L[j][:j])
            row.append(s / L[j][j])
        d = c[0] - mp.fdot(row, row)
        row.append(mp.sqrt(d))
        y.append((v[k] - mp.fdot(row[:k], y)) / row[k])
        L.append(row)
        left -= y[k] ** 2
        out.append(left)
    return [x / base for x in out]


print("1. Tool check: Widom's formula, quoted as eq (5) of math/0401256v2")
mp.mp.dps = 80
a = mp.mpf(1)
n = 60
D = mp.det(mp.matrix(n, n) + mp.matrix([[symbol(i - j, a, 0) for j in range(n)] for i in range(n)]))
widom = mp.cos(a / 2) ** (n * n) * (n * mp.sin(a / 2)) ** (-mp.mpf(1) / 4) * mp.sqrt(mp.pi) * mp.barnesg(mp.mpf(1) / 2) ** 2
check("determinant over formula tends to 1", abs(D / widom - 1) < 1e-3, "n = 60: %s" % mp.nstr(D / widom, 8))

print("2. K1: leftover decoherence after the best later correction")
mp.mp.dps = 60
one = [mp.mpf(1)]
a = mp.mpf(1)
r = ldl_schur(80, a, 0, one)
check("gap: leftover falls to zero", r[80] < 1e-6, "after 20, 40, 80 steps: " + ", ".join(mp.nstr(r[k], 3) for k in (20, 40, 80)))
rate = (r[80] / r[60]) ** (mp.mpf(1) / 20)
check("gap: rate per step is cos^2(a/2)", abs(rate / mp.cos(a / 2) ** 2 - 1) < 1e-2, mp.nstr(rate, 6))
w = ldl_schur(40, a, 1, one)
check("planted: no gap, nothing can be undone", abs(w[40] - 1) < 1e-20)
e = mp.mpf(1) / 1000
f = ldl_schur(120, a, e, one)
szego = e ** (a / mp.pi) / symbol(0, a, e)
x60, x120 = f[60] / szego - 1, f[120] / szego - 1
check("planted: floor inside the gap, levels off at Szego's value", x120 < 0.03 and abs(x60 / x120 - 2) < 0.1,
      "excess %s after 60 steps, %s after 120, so it halves" % (mp.nstr(x60, 3), mp.nstr(x120, 3)))

# A smooth pulse in physical units: k = 1, pulse length 2. Two step sizes must agree.
print("   smooth pulse of length 2/k, later correction of length tau")
curves = {}
for inv, top in ((4, 60), (8, 50)):
    m = 2 * inv
    pulse = [mp.exp(-1 / (1 - ((2 * mp.mpf(i) + 1) / m - 1) ** 2)) for i in range(m)]
    s = ldl_schur(top * inv, mp.mpf(1) / inv, 0, pulse)
    curves[inv] = {tau: s[tau * inv] for tau in range(0, top + 1, 10)}
    print("     step 1/%d: " % inv + ", ".join("%d: %s" % (q, mp.nstr(v_, 3)) for q, v_ in curves[inv].items()))
c4, c8 = curves[4], curves[8]
check("smooth pulse: leftover keeps falling", c4[60] < 0.05 and all(c4[q + 10] < c4[q] for q in range(0, 60, 10)))
check("smooth pulse: the two step sizes agree to 15%", all(abs(c4[q] / c8[q] - 1) < 0.15 for q in range(0, 51, 10)))

print("3. K2: light bending")
t, x, y_, z = sp.symbols("t x y z", real=True)
X = [t, x, y_, z]
eta = sp.diag(-1, 1, 1, 1)
R = sp.sqrt(x**2 + y_**2 + z**2)
phi = -1 / R  # times GM
g = [sp.diff(phi, q) for q in X]
norm = sum(eta[i, i] * g[i] ** 2 for i in range(4))
H = sp.Matrix(4, 4, lambda i, j: 2 * phi * eta[i, j] - 4 * phi * g[i] * g[j] / norm)


def ricci(hm):
    # indices are lowered; eta raises them
    up = lambda i: eta[i, i]
    tr = sum(up(i) * hm[i, i] for i in range(4))
    d = lambda f, *ii: sp.diff(f, *[X[i] for i in ii])
    out = []
    pt = {x: sp.Rational(3, 5), y_: sp.Rational(-7, 5), z: sp.Rational(11, 7)}
    for m_ in range(4):
        for n_ in range(m_, 4):
            ex = sum(up(s_) * (d(hm[s_, m_], s_, n_) + d(hm[s_, n_], s_, m_) - d(hm[m_, n_], s_, s_)) for s_ in range(4)) - d(tr, m_, n_)
            out.append(sp.simplify((ex / 2).subs(pt)))
    return out


check("metric 2 phi eta - 4 phi n n solves the linear vacuum Einstein equations", all(v == 0 for v in ricci(H)))
check("planted: 2 phi eta alone doesn't", any(v != 0 for v in ricci(2 * phi * eta)))


def bend(a_nn, b=1.0):
    """First-order bending of a ray along x at impact b: minus half of the integral of
    d/dy of h_{mn} k^m k^n, k = (1,1,0,0). Towards the mass is positive."""
    hh = 2 * phi * eta + a_nn * sp.Matrix(4, 4, lambda i, j: phi * g[i] * g[j] / norm)
    kk = hh[0, 0] + 2 * hh[0, 1] + hh[1, 1]
    F = sp.lambdify(x, sp.simplify(sp.diff(kk, y_).subs({y_: b, z: 0})), "numpy")
    return -0.5 * quad(lambda q: float(F(q)), -np.inf, np.inf, epsabs=1e-12)[0]


b1 = bend(-4)
check("bending is 4GM/b, as in general relativity", abs(b1 - 4) < 1e-8, "%.10f" % b1)
b0 = bend(0)
check("planted: conformally flat metric gives no bending", abs(b0) < 1e-12)
check("same bending law at b = 3", abs(bend(-4, 3.0) - 4 / 3) < 1e-8)

print("4. K3: noise in the rest frame of the matter")
rng = np.random.default_rng(1)
ET = np.diag([-1.0, 1, 1, 1])


def boost(v):
    v = np.asarray(v, float)
    g_ = 1 / np.sqrt(1 - v @ v)
    L = np.eye(4)
    L[0, 0] = g_
    L[0, 1:] = L[1:, 0] = g_ * v
    L[1:, 1:] += (g_ - 1) * np.outer(v, v) / (v @ v)
    return L


def frame(P):
    return P / np.sqrt(-(P @ ET @ P))


def kernel(b, u):
    """Sum of squares of the components of b in the frame u, for one momentum p."""
    E_ = ET + 2 * np.outer(u, u)
    El = ET @ E_ @ ET  # lower-index Euclidean metric
    return np.real(np.einsum("ab,cd,ac,bd", b.conj(), b, El, El))


ok_cov = ok_pos = True
fixed_fails = False
for _ in range(200):
    # total momentum of three bodies
    P = sum(q * frame(np.array([1.0, *v])) for q, v in zip(rng.uniform(1, 3, 3), rng.uniform(-0.5, 0.5, (3, 3))))
    b_ = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    b_ = b_ + b_.T
    L = boost(rng.uniform(-0.55, 0.55, 3))
    k1, k2 = kernel(b_, frame(P)), kernel(L @ b_ @ L.T, frame(L @ P))
    ok_cov &= abs(k1 / k2 - 1) < 1e-9
    ok_pos &= k1 > 0
    u0 = np.array([1.0, 0, 0, 0])
    fixed_fails |= abs(kernel(b_, u0) / kernel(L @ b_ @ L.T, u0) - 1) > 0.05
check("same decoherence for every observer, when the frame moves with the matter", ok_cov)
check("decoherence is positive for all components", ok_pos)
check("planted: a frame fixed by hand fails the boost test", fixed_fails)
# coherence table: Gaussian inside a momentum sector, zero between sectors
S, sec = rng.normal(size=(12, 5)), rng.integers(0, 3, 12)
G = np.array([[np.exp(-0.5 * np.sum((S[i] - S[j]) ** 2)) * (sec[i] == sec[j]) for j in range(12)] for i in range(12)])
check("a made-up table with the same block structure (random points, not the theory) is positive", np.linalg.eigvalsh(G).min() > -1e-12)

print("5. The symmetry step")


def invariant_forms(gens, eta3):
    """All quadratic forms on symmetric 3x3 tensors that the generators leave alone."""
    idx = [(i, j) for i in range(3) for j in range(i, 3)]
    basis = []
    for i, j in idx:
        m_ = sp.zeros(3)
        m_[i, j] = m_[j, i] = 1
        basis.append(m_)
    coords = lambda m_: [m_[i, j] for i, j in idx]
    q = sp.symbols("q0:21")
    K = sp.zeros(6)
    it = iter(q)
    for i in range(6):
        for j in range(i, 6):
            K[i, j] = K[j, i] = next(it)
    eqs = []
    for g_ in gens:
        Rm = sp.Matrix([coords(g_ * m_ + m_ * g_.T) for m_ in basis]).T
        eqs += list(Rm.T * K + K * Rm)
    sol = sp.solve(eqs, q, dict=True)[0]
    K = K.subs(sol)
    return K, sorted(K.free_symbols, key=str)


bx, by, rz = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]), sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]), sp.Matrix([[0, 0, 0], [0, 0, -1], [0, 1, 0]])
K, free = invariant_forms([bx, by, rz], sp.diag(-1, 1, 1))
# diagonal entries for momentum density T01 and shear T12
m01, s12 = sp.expand(K[1, 1]), sp.expand(K[4, 4])
check("spacelike: two invariant forms, and flow and shear always have opposite signs", len(free) == 2 and sp.simplify(m01 + s12) == 0 and m01 != 0)
rx, ry = sp.Matrix([[0, 0, 0], [0, 0, -1], [0, 1, 0]]), sp.Matrix([[0, 0, 1], [0, 0, 0], [-1, 0, 0]])
rr = sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
K, free = invariant_forms([rx, ry, rr], sp.eye(3))
check("planted: at timelike momentum they have the same sign", len(free) == 2 and sp.simplify(K[1, 1] - K[4, 4]) == 0)

print("\n%s" % ("ALL CHECKS PASSED" if not bad else "FAILED: " + "; ".join(bad)))
sys.exit(bool(bad))
