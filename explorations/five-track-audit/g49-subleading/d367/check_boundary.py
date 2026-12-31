"""Checks for BOUNDARY.md. numpy only, single thread, about 20 s. Exits nonzero on failure."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys
from itertools import product
from math import erf, exp, factorial, pi, sqrt, cos, sin, tan, tanh, gamma
import numpy as np

FAIL = []


def ok(name, cond, note=""):
    print(("pass  " if cond else "FAIL  ") + name + ("   " + note if note else ""))
    if not cond:
        FAIL.append(name)


# ---------------------------------------------------------------- 1. charges
def algebra():
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1]).astype(complex)]
    I = np.eye(2)

    def kron(*a):
        r = np.eye(1)
        for x in a:
            r = np.kron(r, x)
        return r
    G = []
    for k in range(5):
        for j in (0, 1):
            G.append(kron(*([s[2]] * k + [s[j]] + [I] * (4 - k))))
    one = np.eye(32)
    chi = np.eye(32, dtype=complex)
    for g in G:
        chi = chi @ g
    chi = chi * (1 / chi[0, 0])
    # C with C G C^-1 = -G^T : product of the symmetric (or antisymmetric) gammas
    best = None
    for sel in (0, 1):
        C = np.eye(32, dtype=complex)
        for g in G[sel::2]:
            C = C @ g
        for sg in (1, -1):
            if all(np.allclose(C @ g, sg * g.T @ C) for g in G):
                P = (one + chi) / 2
                b = P.T @ C @ G[0] @ P
                if np.linalg.norm(b) > 1 and np.allclose(b, b.T):
                    best = C
    C = best
    w, v = np.linalg.eigh((chi + chi.conj().T) / 2)
    W = v[:, w > .5]                                   # 16 Weyl parameters
    P4 = G[0] @ G[1] @ G[2] @ G[3]
    ev, uu = np.linalg.eigh(W.conj().T @ P4 @ W)
    dot, und = W @ uu[:, ev > 0], W @ uu[:, ev < 0]

    def B(p, a, b):                                    # {Q_L,Q_L}+{Q_R,Q_R} at closed momentum p
        m = C @ sum(p[i] * G[i] for i in range(10))
        return a[0].T @ m @ b[0] + a[1].T @ m @ b[1]
    rng = np.random.default_rng(1)
    pt = np.r_[np.zeros(4), rng.normal(size=6)]        # transverse to the D3
    pl = np.r_[rng.normal(size=4), np.zeros(6)]        # along the D3
    good, brk = True, None
    for J in (0.07, 0.21, 0.4):
        for sgn in (1, -1):                            # choose the rotation that acts on the dotted block
            L = (G[0] @ G[1] + sgn * G[2] @ G[3]) / 2
            if np.linalg.norm(L @ dot) > 1:
                break
        K = L                                          # K^2=-1 on dotted, 0 on undotted
        R = one + sin(2 * pi * J) * K + (1 - cos(2 * pi * J)) * K @ K
        beta = 1j * P4 @ R
        D3d, D3u = (dot, beta @ dot), (und, beta @ und)
        # D3 boundary condition annihilated: null for every transverse momentum
        good &= max(abs(B(pt, D3d, D3d)).max(), abs(B(pt, D3u, D3u)).max(), abs(B(pt, D3d, D3u)).max()) < 1e-10
        # dotted-dotted has no translation along the D3 either; dotted-undotted gives only that one
        good &= abs(B(pl, D3d, D3d)).max() < 1e-10 and abs(B(pl, D3d, D3u)).max() > 1e-2
        # U' = U + M V :  u=(eps_L - i eps_R)/2 , v=(eps_L + i eps_R)/2
        u, vv = (D3d[0] - 1j * D3d[1]) / 2, (D3d[0] + 1j * D3d[1]) / 2
        good &= np.allclose(u + vv, D3d[0]) and np.allclose(1j * (u - vv), D3d[1])
        a, c = dot.conj().T @ u, dot.conj().T @ vv
        M = c @ np.linalg.inv(a)
        good &= np.allclose(sorted(np.linalg.eigvals(M).imag), sorted([tan(pi * J)] * 4 + [-tan(pi * J)] * 4))
        good &= abs(abs(np.linalg.det(M)) - tan(pi * J) ** 8) < 1e-9 * max(1, tan(pi * J) ** 8)
        # undotted D3 charges are exactly the ones that move theta (pure V type) for every flux
        good &= np.allclose(D3u[1], -1j * D3u[0])
        U, V = (dot, 1j * dot), (dot, -1j * dot)
        good &= abs(B(pt, U, U)).max() < 1e-10 and abs(B(pt, V, V)).max() < 1e-10 and abs(B(pt, U, V)).max() > .1
        # a flux with an anti-self-dual part or an unrotated V admixture breaks closure
        bad = (dot, 1j * dot @ np.diag([1.3] + [1] * 7))
        brk = abs(B(pt, bad, bad)).max()
    ok("32-component algebra: U'=U+M(F)V closes without transverse translation, det M=tan^8", good)
    ok("  negative control: a wrong gluing does not close", brk > 1e-2)


# ---------------------------------------------------- 2. oscillators at finite flux
def octonions():
    triples = [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)]

    def mul(i, j):
        if i == 0:
            return 1, j
        if j == 0:
            return 1, i
        if i == j:
            return -1, 0
        for t in triples:
            for k in range(3):
                x, y, z = t[k], t[(k + 1) % 3], t[(k + 2) % 3]
                if (i, j) == (x, y):
                    return 1, z
                if (i, j) == (y, x):
                    return -1, z
    g = []
    for i in range(1, 8):
        m = np.zeros((8, 8))
        for j in range(8):
            sg, z = mul(i, j)
            m[z, j] = sg
        g.append(m)
    return g + [np.eye(8)]


class Gr:
    """matrix-valued polynomial in four Grassmann variables, keyed by bit mask"""

    def __init__(s, d):
        s.d = d

    @staticmethod
    def sign(a, b):
        n = 0
        for i in range(4):
            if b >> i & 1:
                n += bin(a >> (i + 1)).count("1")
        return -1 if n % 2 else 1

    def __mul__(s, o):
        r = {}
        for a, x in s.d.items():
            for b, y in o.d.items():
                if a & b == 0:
                    r[a | b] = r.get(a | b, 0) + Gr.sign(a, b) * (x @ y if np.ndim(x) and np.ndim(y) else x * y)
        return Gr(r)


def oscillators():
    g = octonions()
    Z = np.zeros((8, 8))
    MV = np.diag([-1.] * 4 + [1.] * 4)
    MS = g[0] @ g[1].T @ g[2] @ g[3].T
    MD = g[0].T @ g[1] @ g[2].T @ g[3]
    Q = []
    for a in range(8):
        Bm = np.array([x[:, a] for x in g])
        Q.append(np.block([[Z, Bm], [Bm.T, Z]]))
    ev, vec = np.linalg.eigh(MD)
    U = vec[:, ev > 0]
    Qc = [sum(U[a, i] * Q[a] for a in range(8)) for i in range(4)]
    R0 = np.block([[MV, Z], [Z, MS]])
    par = np.diag([1.] * 8 + [-1.] * 8)
    found = False
    for sgn in (1, -1):
        KD = g[0].T @ g[1] + sgn * g[2].T @ g[3]
        if np.linalg.norm(KD @ U) < 1:
            continue
        found = True
        K = sum(KD[i, j] * Q[i] @ Q[j] for i, j in product(range(8), repeat=2)) / 4
        kk = U.T @ KD @ U
    assert found
    lam = abs(np.linalg.eigvals(kk)).max()             # KD^2=-lam^2 on the lifted block
    A1 = {1 << i: par @ Qc[i] for i in range(4)}
    A = Gr(dict(A1))
    eA = Gr({0: np.eye(16)})
    term = Gr({0: np.eye(16)})
    for n in range(1, 5):
        term = term * A
        for k, x in term.d.items():
            eA.d[k] = eA.d.get(k, 0) + x / factorial(n)
    omega = {}
    for i in range(4):
        for j in range(i + 1, 4):
            omega[(1 << i) | (1 << j)] = kk[i, j]
    om = Gr(omega)
    om2 = om * om
    worst, evenbad, kapp, wild = 0, 0, [], 0
    wK, vK = np.linalg.eig(K)
    unit = abs(wK.imag).max() / 2.                     # largest rotation eigenvalue is exp(2ia)
    for a in (0.17, 0.55, 1.1):
        eK = (vK @ np.diag(np.exp(wK * a / unit)) @ np.linalg.inv(vK)).real
        X = Gr({k: R0 @ eK @ x for k, x in eA.d.items()})
        Xm = Gr({0: np.eye(16)})
        kap = None
        for m in range(1, 8):
            Xm = Xm * X
            st = {k: np.trace(par @ x) for k, x in Xm.d.items()}
            body = 4 * (1 - (-1) ** m) * (1 - cos(2 * a * m))
            worst = max(worst, abs(st[0] - body))
            if m % 2 == 0:
                evenbad = max(evenbad, max(abs(x) for x in st.values()))
                continue
            if kap is None:
                k0 = max(omega, key=lambda q: abs(omega[q]))
                kap = st[k0] / (omega[k0] * body / tan(a))
                kapp.append(kap)
            for mask in range(1, 16):
                nb = bin(mask).count("1")
                want = 0
                if nb == 2:
                    want = body * m * kap / tan(a) * omega.get(mask, 0)
                if nb == 4:
                    want = body * (m * kap / tan(a)) ** 2 / 2 * om2.d.get(15, 0)
                worst = max(worst, abs(st.get(mask, 0) - want))
            if m == 3:                                 # control: no factor m in the exponent
                wild = abs(st[k0] - body * kap / tan(a) * omega[k0])
    ok("all-level Ward identity: Str(X e^A)^m = exp(m kappa omega cot a) Str X^m, m=1..7, three finite angles",
       worst < 1e-9 and evenbad < 1e-9 and np.ptp(kapp) < 1e-9 and abs(kapp[0]) > .01,
       "max defect %.1e, kappa %.4f" % (max(worst, evenbad), kapp[0]))
    ok("  negative control: level-independent shift fails", wild > 1e-2)
    # exact self annulus of any two self-dually fluxed D3 boundary states
    sf = 0
    for al in (0.3, 1.0, 2.5):
        E = (vK @ np.diag(np.exp(wK * al)) @ np.linalg.inv(vK)).real
        sf = max(sf, abs(np.trace(par @ E)))
    ok("D3(f)-D3(f') annulus with self-dual fluxes vanishes level by level", sf < 1e-9)


# --------------------------------------------------- 3. full tower annulus, imaginary angle
GX, GW = np.polynomial.legendre.leggauss(60)


def quad_nodes(cuts):
    x, w = [], []
    for a, b in zip(cuts[:-1], cuts[1:]):
        x.append((a + b) / 2 + (b - a) / 2 * GX)
        w.append((b - a) / 2 * GW)
    return np.concatenate(x), np.concatenate(w)


LLO, WLO = quad_nodes([1e-9, .02, .06, .12, .25, .5, 1.])
LHI, WHI = quad_nodes([1., 2., 4., 8., 14.])


def Z_closed(l, s):                                    # product form, good for l<=1
    t = 1 / l
    lam = np.cosh(2 * pi * s)
    R = np.ones_like(l)
    for n in range(1, 12):
        r = np.exp(-2 * pi * t * n)
        R *= ((1 - 2 * r * lam + r * r) / (1 + 2 * r * lam + r * r)) ** 2 * ((1 + r) / (1 - r)) ** 4
    return -4 * l * l * np.tanh(pi * s) ** 2 * R


def Z_open(l, s, kmax=40):                             # positive-weight Fourier form, good for l>=1
    k = np.arange(1, kmax + 1)[:, None]
    w = k ** 3 * np.exp(-pi * l * (k - 1)) / (1 - np.exp(-2 * pi * l * k))
    w = w / w.sum(0)
    return -4 * (w * np.sin(k * pi * l * s) ** 2 / k ** 2).sum(0)


def Mjet(h, s):                                        # massive exponent and three h derivatives
    lo = (Z_closed(LLO, s) + 4 * np.sin(pi * LLO * s) ** 2) / LLO * WLO
    hi = (Z_open(LHI, s) + 4 * np.sin(pi * LHI * s) ** 2) / LHI * WHI
    l = np.concatenate([LLO, LHI])
    f = np.concatenate([lo, hi]) * np.exp(-2 * pi * l * h)
    return [np.sum(f * (-2 * pi * l) ** k) for k in range(4)]


def Cjet_direct(h, s):                                 # h large: integrate Z itself
    f = np.concatenate([Z_closed(LLO, s) / LLO * WLO, Z_open(LHI, s) / LHI * WHI])
    l = np.concatenate([LLO, LHI])
    f = f * np.exp(-2 * pi * l * h)
    return [np.sum(f * (-2 * pi * l) ** k) for k in range(4)]


def surface(h, s, tower=True, direct=False):
    """4 h^3 d/dh Laplacian(e^C) = int_0^h dh h^2 Laplacian^2 e^C (minus value at 0)"""
    if direct:
        c = Cjet_direct(h, s)
    else:
        q = h + 1j * s                                 # log B0 = 2 log h - 2 Re log q
        c = [2 * np.log(h) - 2 * np.log(abs(q)), 2 / h - 2 * (1 / q).real,
             -2 / h ** 2 + 2 * (1 / q ** 2).real, 4 / h ** 3 - 4 * (1 / q ** 3).real]
        if tower:
            c = [a + b for a, b in zip(c, Mjet(h, s))]
    e = exp(c[0])
    d2 = e * (c[2] + c[1] ** 2)
    d3 = e * (c[3] + 3 * c[1] * c[2] + c[1] ** 3)
    return 4 * h ** 3 * (4 * h * d3 + 16 * d2)


def tower():
    l = np.array([.7, 1., 1.3])
    ok("open and closed forms of the exact annulus agree", all(np.allclose(Z_closed(l, s), Z_open(l, s), rtol=1e-9)
                                                                for s in (.1, .6, 1.4)))
    rows, good = [], True
    for s in (.15, .5, 1.):
        d = (tanh(pi * s) / pi) ** 2
        big = [surface(h, s, direct=True) / (-320 * d * d * h ** -3) for h in (4., 8., 16.)]
        small = [surface(h, s) / max(s, 1) for h in (1e-2, 1e-3, 1e-4)]
        good &= abs(big[2] - 1) < 2e-2 and abs(big[2] - 1) < abs(big[0] - 1) + 1e-6
        good &= abs(small[2]) < 1e-3 and abs(small[2]) < abs(small[0]) + 1e-12
        rows.append("s=%.2f: %.4f" % (s, big[2]))
    ok("surface term dies as h^-3 with the coefficient -320 d^2 of half the squared massless exchange; it also dies at h=0",
       good, "; ".join(rows))
    # joint limit: mass at zero relative flux, with the complete tower
    out, good = [], True
    x, w = quad_nodes([0., .5, 1, 2, 4, 8, 16, 32, 64, 128, 256])
    for a in (.05, .3):
        val = {}
        for tw in (True, False):
            v = []
            for H in (2e-3, 1e-3):
                s = x * H
                keep = s < 9 * sqrt(2 * a)
                Ga = np.exp(-s * s / (4 * a)) / (4 * pi * a) ** 1.5
                tot = 0.
                for si, wi, gi in zip(s[keep], w[keep] * H, Ga[keep]):
                    al = (pi * si / tanh(pi * si)) ** 4 if tw else 1.
                    tot += wi * 4 * pi * si ** 2 * gi * (pi ** 3 / 2) * al / (256 * si ** 4) * (-surface(H, si, tw))
                v.append(tot * (4 * pi * a) ** 1.5 / (pi ** 5 / 8))
            val[tw] = 2 * v[1] - v[0]
        good &= abs(val[True] - 1) < 5e-3 and abs(val[False] - 1) < 5e-3
        out.append("a=%.2f: tower %.5f, light %.5f" % (a, val[True], val[False]))
    ok("integrated top = (pi^5/8) delta^3 with and without the massive tower", good, "; ".join(out))
    # massive J^4 h coefficient and the truncated counterexample
    s = .02
    m = Mjet(0., s)
    z5 = sum(k ** -5. for k in range(1, 4000))
    z3 = sum(k ** -3. for k in range(1, 40000))
    a0, a1 = m[0] / s ** 4, m[1] / s ** 4
    ok("massive body = J^4(A0 + A1 h + ...), A1=-16 pi^4 zeta(5) nonzero",
       abs(a0 / (28 * pi ** 4 * z3 / 15) - 1) < 1e-2 and abs(a1 / (-16 * pi ** 4 * z5) - 1) < 1e-2,
       "A0 %.2f, A1 %.1f" % (a0, a1))


# ------------------------------------------------ 4. order-by-order surface terms
def truncated():
    # X=h^q h^2/(h^2+s^2)=sum (-1)^j s^2j h^(q-2j); 4h^3 d_h Lap h^p = 16 p(p+2)(p-1) h^(p+1)
    table = {}
    for q in range(0, 6):
        fin = [(j, (-1) ** j * 16 * (q - 2 * j) * (q - 2 * j + 2) * (q - 2 * j - 1)) for j in range(6)]
        table[q] = ([(j, c) for j, c in fin if c and q - 2 * j + 1 > 0], [(j, c) for j, c in fin if c and q - 2 * j + 1 == 0])
    ok("truncated vertex J^4: no surface", table[0] == ([], []))
    ok("truncated vertex J^4 h (order alpha'^5): FINITE surface -32 s^2, so (4) of PROOF fails term by term",
       table[1] == ([], [(1, -32)]))
    ok("truncated vertex J^4 h^2: DIVERGENT surface", len(table[2][0]) > 0)
    # direct quadrature of the finite one:  h^2 Lap^2 (h^3/(h^2+s^2))
    s = .7
    f = lambda h: h ** 3 / (h * h + s * s)
    # jets of h - s^2 h/(h^2+s^2) = h - s^2 Re 1/(h+is)
    tot = 0
    x, w = quad_nodes([0, .3, .7, 1.5, 3, 8, 20, 60, 200, 1000, 10000, 1e5])
    q = x + 1j * s
    d = [None, None] + [-(s * s) * ((-1) ** k * factorial(k) / q ** (k + 1)).real for k in (2, 3, 4)]
    lap2 = 16 * x * x * d[4] + 128 * x * d[3] + 192 * d[2]
    tot = np.sum(w * x * x * lap2)
    ok("  direct quadrature agrees", abs(tot / (-32 * s * s) - 1) < 1e-3, "%.5f" % (tot / (s * s)))
    # insertion h^n in the leading light top F0=d_h^4 1/(h^2+s^2)/16: shell integral over H<h<2H
    pw = []
    for n in (1, 2, 3):
        v = []
        for H in (50., 100.):
            x, w = quad_nodes([H, 2 * H])
            F0 = 24 / 16 * (-(1 / (x + 1j * s) ** 5).imag / s)
            v.append(np.sum(w * x ** (2 + n) * F0))
        pw.append(np.log2(v[1] / v[0]))
    ok("weight-2n insertions: large-h shells scale as h^(n-3), so convergent for n=1,2 and logarithmic at n=3",
       all(abs(q - (n - 3)) < 1e-2 for q, n in zip(pw, (1, 2, 3))), " ".join("%.3f" % q for q in pw))


# ---------------------------------------------------------- 5. compact transverse circle
def circle():
    L = 1.

    def grad2(r, y):                                   # |grad C|^2 averaged, C=sum 1/rho^4, by images plus integral tail
        n = np.arange(-400, 401)[:, None]
        u = y[None, :] + n * L
        rho2 = r * r + u * u
        cr = (-4 * r / rho2 ** 3).sum(0)
        cy = (-4 * u / rho2 ** 3).sum(0)
        return (cr ** 2 + cy ** 2)
    y = (np.arange(200) + .5) / 200 * L

    def flux(r):
        e = 1e-4 * r
        d = (grad2(r + e, y).mean() - grad2(r - e, y).mean()) / (2 * e) * L
        return 8 * pi ** 2 / 3 * r ** 4 * d
    big = [flux(r) / (-48 * pi ** 4 / L * r ** -5) for r in (2., 4., 8.)]
    fl = [abs(flux(r)) for r in (1., 2., 4., 8., 16.)]
    ok("R^5 x S^1: surface term of the squared massless exchange dies as 1/(L r^5)",
       abs(big[-1] - 1) < 1e-2 and all(a > b for a, b in zip(fl, fl[1:])), "ratios " + " ".join("%.4f" % b for b in big))


# ------------------------------------------- 6. smooth function defeating section 4 as written
def smooth():
    x, w = quad_nodes([0, 1, 2, 4, 7, 11, 16])
    good = True

    def phi(u):
        return u * erf(u) + exp(-u * u) / sqrt(pi)
    for u in (.2, .9, 2.3):
        # density r - 1/(2r) in W space, source 2u.W
        num = np.sum(w * 4 * pi * x * x * np.exp(-x * x) * np.sinh(2 * u * x) / (2 * u * x) * (x - 1 / (2 * x)))
        good &= abs(num / (pi ** 1.5 * exp(u * u)) - phi(u)) < 1e-9
    ser = [(-1) ** (n + 1) / (sqrt(pi) * factorial(n) * (2 * n - 1)) for n in range(40)]
    good &= all(abs(sum(c * u ** (2 * n) for n, c in enumerate(ser)) - phi(u)) < 1e-9 for u in (.3, 1., 1.7))
    good &= abs(phi(5.) - 5.) < 1e-10 and abs(ser[2]) > .05
    ok("phi=|u|erf|u|+exp(-u^2)/sqrt(pi) is entire in u^2, equals |u| to all orders, quartic term %.4f" % ser[2], good)


def defect():
    # 2 pi/g (1-cos 2 pi J) against J^2/(4a), a=g/(16 pi^3); D310/BPS.md
    g, J = 1e-3, 1e-4
    lead = 2 * pi / g * (1 - cos(2 * pi * J)) / (J * J * 16 * pi ** 3 / (4 * g))
    r = [(2 * pi / g * (1 - cos(2 * pi * j)) - 4 * pi ** 3 * j * j / g) / (j ** 4 / g) for j in (.02, .01)]
    ok("classical binding: leading unit matches SWY and next term is J^4/g, no |J|^3/g",
       abs(lead - 1) < 1e-5 and abs(r[1] / (-4 * pi ** 5 / 3) - 1) < 1e-2)


for f in (algebra, oscillators, tower, truncated, circle, smooth, defect):
    f()
print("failures:", FAIL)
sys.exit(bool(FAIL))
