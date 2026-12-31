"""Checks for SOURCE.md. numpy only, one thread, a few seconds. Exits nonzero on failure."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import erf, exp, factorial, gamma, lgamma, pi, sqrt
import numpy as np

rng = np.random.default_rng(367)


def close(a, b, eps=1e-9, why=""):
    assert abs(a - b) <= eps * (1 + abs(a) + abs(b)), (why, a, b)
    

# Euclidean spinors of SWY (A.2): sigma=(1,i tau), sigmabar=(1,-i tau), p.sigma = lam lamt, det = p^2
tau = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1. + 0j, -1])]
sig = [np.eye(2, dtype=complex)] + [1j * t for t in tau]
sib = [np.eye(2, dtype=complex)] + [-1j * t for t in tau]
eps2 = np.array([[0, 1], [-1, 0]], complex)
S = [[(sig[m] @ sib[n] - sig[n] @ sib[m]) / 2 for n in range(4)] for m in range(4)]
Sb = [[(sib[m] @ sig[n] - sib[n] @ sig[m]) / 2 for n in range(4)] for m in range(4)]
etab = np.array([[[np.trace(Sb[m][n] @ t) / 2j for n in range(4)] for m in range(4)] for t in tau])
eta = np.array([[[np.trace(S[m][n] @ t) / 2j for n in range(4)] for m in range(4)] for t in tau])


def br(a, b):
    return a[0] * b[1] - a[1] * b[0]


def vec(M):
    return np.array([np.trace(sib[m] @ M) / 2 for m in range(4)])


def kinematics():
    c = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)
    l, lt = c(4, 2), c(4, 2)
    # fix lamt_3, lamt_4 by momentum conservation
    P = sum(np.outer(l[i], lt[i]) for i in (0, 1))
    lt[2:] = -np.linalg.solve(l[2:].T, P)
    return l, lt


def pol(l, lt, h):
    r = rng.normal(size=2) + 1j * rng.normal(size=2)
    M = np.outer(r, lt) / br(r, l) if h > 0 else np.outer(l, r) / br(lt, r)
    return vec(sqrt(2) * M)


def F(e, k):
    return np.outer(e, k) - np.outer(k, e)


def tensorK(Fs):
    t = lambda *i: np.trace(np.linalg.multi_dot([Fs[j] for j in i]))
    s = 8 * (t(0, 1, 2, 3) + t(0, 2, 1, 3) + t(0, 1, 3, 2))
    s -= 2 * (t(0, 1) * t(2, 3) + t(0, 2) * t(1, 3) + t(0, 3) * t(1, 2))
    return s / 16


def ward_kernel():
    """Joint kernel of Qbar = sum lamt_i d/d eta_i. Full algebra in one flavour; 16 etas to degree 4."""
    l, lt = kinematics()

    def op(n, k, coeff):                       # coeff[i] d/d eta_i : L^k -> L^(k-1)
        src = list(combinations(range(n), k))
        dst = {s: i for i, s in enumerate(combinations(range(n), k - 1))}
        A = np.zeros((len(dst), len(src)), complex)
        for j, s in enumerate(src):
            for pos, i in enumerate(s):
                if coeff[i]:
                    A[dst[s[:pos] + s[pos + 1:]], j] += (-1) ** pos * coeff[i]
        return A
    one = [1]
    for k in range(1, 5):
        A = np.vstack([op(4, k, lt[:, a]) for a in (0, 1)])
        one.append(A.shape[1] - np.linalg.matrix_rank(A, 1e-9))
    assert one == [1, 2, 1, 0, 0], one         # 1, q^1, q^2, q^1q^2
    want = [1, 8, 28, 56]                      # Lambda^k of the eight q
    for k in range(1, 4):
        ops = []
        for A_, a in product(range(4), range(2)):
            c = np.zeros(16, complex)
            c[4 * A_:4 * A_ + 4] = lt[:, a]
            ops.append(op(16, k, c))
        M = np.vstack(ops)
        G = M.conj().T @ M                     # smaller; squared singular values
        ev = np.linalg.eigvalsh(G)
        assert (ev < 1e-9 * ev[-1]).sum() == want[k], (k, (ev < 1e-9 * ev[-1]).sum())
    # q really is in the kernel, and only because of momentum conservation
    close(np.abs(np.einsum("ia,ib->ab", l, lt)).max(), 0)


def helicities():
    l, lt = kinematics()
    k = [vec(np.outer(l[i], lt[i])) for i in range(4)]
    an = lambda i, j: br(l[i], l[j])
    sq = lambda i, j: br(lt[i], lt[j])
    s = lambda i, j: 2 * k[i] @ k[j]
    for i, j in combinations(range(4), 2):
        close(s(i, j), an(i, j) * sq(i, j), why="p.q")
    V = s(0, 1) ** 2 + s(0, 2) ** 2 + s(0, 3) ** 2
    pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
    X = sum(sq(*p) ** 2 * sq(*q) ** 2 for p, q in pairs)
    # Bose symmetric prefactor
    f = [sq(*p) ** 2 * sq(*q) ** 2 / s(*p) ** 2 for p, q in pairs]
    close(f[0], f[1]); close(f[0], f[2]); close(X, f[0] * V)
    # every photon component of delta^8(q) X / 4 is K V (K from the t8 trace formula)
    for m in combinations(range(4), 2):
        e = [pol(l[i], lt[i], -1 if i in m else 1) for i in range(4)]
        close(an(*m) ** 4 * X / 4, tensorK([F(e[i], k[i]) for i in range(4)]) * V, why="photon")
    for m in [(), (0,), (0, 1, 2), (0, 1, 2, 3)]:
        e = [pol(l[i], lt[i], -1 if i in m else 1) for i in range(4)]
        assert abs(tensorK([F(e[i], k[i]) for i in range(4)])) < 1e-8
    # four copies of one real scalar (phi_12+phi_34)/sqrt2
    sc = sum(an(*p) ** 2 * an(*q) ** 2 * 2 for p, q in pairs) / 4
    close(sc * X / 4, V * V / 8, why="scalar K=V/8")
    # dotted flux is annihilated by undotted Q: no undotted component
    ep = pol(l[0], lt[0], 1)
    assert max(abs(np.einsum("mn,cmn", np.outer(ep, k[0]), eta))) < 1e-9
    # F1.F2=[12]^2 and F^c F^c = F.F/4
    e1, e2 = pol(l[0], lt[0], 1), pol(l[1], lt[1], 1)
    F1, F2 = F(e1, k[0]), F(e2, k[1])
    c1, c2 = (np.einsum("mn,cmn->c", A, etab) / 4 for A in (F1, F2))
    close(np.sum(F1 * F2), sq(0, 1) ** 2, why="FF"); close(4 * c1 @ c2, np.sum(F1 * F2))
    return l, lt, k, X, V


def swy(l, lt, k, X, V):
    """SWY (3.7),(3.8),(3.14),(3.15) and the overall number, alpha'=tau_2=1."""
    e = [pol(l[0], lt[0], 1), pol(l[1], lt[1], 1), pol(l[2], lt[2], -1), pol(l[3], lt[3], -1)]
    K = tensorK([F(e[i], k[i]) for i in range(4)])
    d = np.eye(3)
    D = lambda a, b: np.einsum("ab,cd->abcd" if (a, b) == (0, 1) else "ac,bd->abcd" if (a, b) == (0, 2)
                               else "ad,bc->abcd", d, d)
    T1 = D(0, 1) + D(0, 2) + D(0, 3)
    T2 = 3 * D(0, 1) + 3 * D(0, 3) - 2 * D(0, 2)
    A = [np.einsum("cmn,m,n", etab, e[i], k[i]) for i in (0, 1)]
    # e_rho k_s k^lam k_nu  etab_{mu nu} eta^c_{rho s} eta^c'_{lam mu}
    R = [np.einsum("cmn,m,n", eta, e[i], k[i]) for i in (2, 3)]
    N = [np.einsum("dmn,n,clm,l->dc", etab, k[i], eta, k[i]) for i in (2, 3)]
    # (3.10) pairs theta-bilinears in the order (rho3 s3),(rho4 s4),(lam3 mu3),(lam4 mu4)
    val = np.einsum("abcd,efgh,a,b,cg,dh,e,f", T1, T2, A[0], A[1], N[0], N[1], R[0], R[1])
    close(3 * 2 ** 5 / 576 * val, 4 * K * V, why="(3.14)->(3.15)")
    # (3.8)/(3.7) = s^4 prod_A (theta^A lam): read off s^4
    i = 2
    ep = pol(l[i], lt[i], 1)
    Xm = sum(e[2][r] * k[i][s] * S[r][s] for r in range(4) for s in range(4)) @ eps2
    num = np.zeros((3, 2, 2, 2, 2), complex)
    Yc = [sum(k[i][a] * k[i][n] * etab[c][m][n] * S[a][m] for a in range(4) for m in range(4)
              for n in range(4)) @ eps2 for c in range(3)]
    for a in product((0, 1), repeat=4):
        for c in range(3):
            num[(c,) + a] = 2 * sum(Xm[a[p[0]], a[p[1]]] * Yc[c][a[p[2]], a[p[3]]]
                                    for p in permutations(range(4)))
    den = np.einsum("cmn,m,n", etab, ep, k[i])
    c = np.argmax(abs(den))
    s4 = None
    for v in (l[i], eps2 @ l[i], eps2.T @ l[i]):
        T = np.einsum("a,b,c,d", v, v, v, v)
        r = num[c] / T
        if np.ptp(r.real) + np.ptp(r.imag) < 1e-8 * abs(r).max():
            s4 = -r[0, 0, 0, 0] / 24 * 2 ** -8 / den[c]
    assert s4 is not None
    close(abs(s4), 1 / 64, why="s^4 = alpha'/64")
    # flux Gaussian: kappa from (3.7),(2.24),(A.35) against BPS energy + DBI kinetic term
    cc = 1 / (16 * pi ** 3)                                # alpha'^2 g_YM^2/2
    gs = 16 * pi ** 2.5
    J1 = 2 * 2 ** -1.5 * pi ** -.75 * sqrt(gs)              # J^c for unit canonical F^c
    kap = J1 ** 2 / (4 * cc)
    T3 = 1 / (2 * pi) ** 3
    kapB = 2 * (2 * pi) / T3                                # b(1-cos 2 arctan f) -> 2 b f^2, F=sqrt(T3) f
    close(kap, 32 * pi ** 4); close(kapB, kap, why="kappa")
    # SWY stripped measure; exponent n2 is the power of two in front of (3.4)
    N0 = lambda n2: 2. ** n2 * pi ** -14 * pi ** 4 * (pi / cc) ** 1.5
    # quartic kappa^2/2 (F.F)^2 polarised is kappa^2 X/4 ... (F^c_i F^c_j=[ij]^2/4)
    quart = kap ** 2 / 2 * 8 / 16 * X * br(l[2], l[3]) ** 4
    target = 4 * pi ** 4 * K * V
    close(N0(-2) * abs(s4) ** 2 * quart, target, why="SWY measure")
    close(N0(-6) * abs(s4) ** 2 * quart * 16, target, why="(3.4) prefactor is 2^4 low")
    # independent measure: one D0-D4 bound multiplet, broken charges {Q,Q}=4M, {Q,Qbar}=2p, M beta=b
    b = 2 * pi
    N0q = (1 / (2 * pi * b)) ** 2 / 4 ** 4                  # (M/2 pi beta)^2 (4M)^-4
    close(N0q * 2 ** 4 * quart, target, why="index measure")


def clifford():
    """Str gamma_1...gamma_8 = +-1 for {g,g}=1 on the 16-state multiplet."""
    g, z = [], np.eye(1)
    P = tau[2]
    for i in range(4):
        for t in tau[:2]:
            m = np.eye(1)
            for j in range(4):
                m = np.kron(m, P if j < i else t if j == i else np.eye(2))
            g.append(m / sqrt(2))
    par = z
    for j in range(4):
        par = np.kron(par, P)
    close(abs(np.trace(par @ np.linalg.multi_dot(g))), 1)
    for r in (2, 4, 6):
        assert abs(np.trace(par @ np.linalg.multi_dot(g[:r]))) < 1e-12


def rows():
    """phi(u) for the six-term grading; mu=|u| scaled, x=mu^2. y_n=Y+p2 n+L/(n+1)."""
    m = lambda n: exp(lgamma(n + 2) - lgamma(n + 1.5))
    def series(mu, Y, p2, L):
        x, t, s = mu * mu, exp(-mu * mu), 0.
        for n in range(400):
            s += t * m(n) * (Y + p2 * n + L / (n + 1)); t *= x / (n + 1)
        return s
    def closed(mu, Y, p2, L):
        E, G = erf(mu), exp(-mu * mu) / sqrt(pi)
        g = (mu + .5 / mu) * E + G
        dg = (1 - .5 / mu ** 2) * E + (mu + .5 / mu) * 2 * G - 2 * mu * G
        return Y * g + p2 * (mu * mu * g + mu / 2 * dg) + L * E / mu
    tail = lambda Y, p2, L: Y / 2 - p2 / 4 + L
    for c in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (.3, -.7, 1.1)]:
        for mu in (.4, 1.7, 5.):
            close(series(mu, *c), closed(mu, *c), 1e-8, "closed form")
        mu = 9.
        poly = c[1] * mu ** 3 + (c[0] + c[1]) * mu
        close((closed(mu, *c) - poly) * mu, tail(*c), 1e-9, "tail")
    # smooth, no 1/u tail, nonzero quartic: refutes 'only |u|,|u|^3' unless exp(-u^2) terms are excluded
    c = (.5, 1., 0.)
    assert abs(tail(*c)) < 1e-14 and abs(c[0] + 2 * c[1] + c[2] / 3) > 2
    # protected rows y0=y1=0 leave Y=-L, p2=L/2; their tail is 3L/8, so 'no 1/u tail' then gives zero
    L = Q(1); Y, p2 = -L, L / 2
    assert Y + L == 0 and Y + p2 + L / 2 == 0
    assert Y / 2 - p2 / 4 + L == Q(3, 8) and Y + 2 * p2 + L / 3 == Q(1, 3)


def graphs():
    """Degree of graphs with one charge-one vertex. d-2 adds along open trees; each D3 loop adds 2.
    Charge-one n-photon vertex: d>=4+n (n=3 absent). DBI 2m-point vertex: d=2m."""
    open_graphs = set()
    for n1 in (2, 4, 6):                                   # legs on the charge-one vertex
        for dbi in [()] + [(a,) for a in (4, 6, 8)] + [(4, 4), (4, 6), (6, 6), (4, 4, 4)]:
            legs = n1 + sum(dbi)
            if (legs - 4) % 2 or legs < 4:
                continue
            I = (legs - 4) // 2
            Lp = I - len(dbi)
            if Lp < 0:
                continue
            deg = 4 + n1 + sum(dbi) + 4 * Lp - 2 * I
            if deg <= 8:
                open_graphs.add((n1, dbi, Lp, deg))
    # 4-point contact at 8 and one graph: self-energy on an external leg, which vanishes on shell
    assert open_graphs == {(4, (), 0, 8), (2, (4,), 0, 8)}, open_graphs
    # closed line between branes: 1/k^2 integrated over six transverse momenta adds 4
    assert 2 + 2 + 4 == 8                                   # F^2-F^2 disk exchange: charge ZERO log
    assert 6 + 2 + 4 == 12                                  # charge-one D^2RF^2 row n=1 to an F^2 disk
    assert 4 + 2 * (2 + 4) == 16                            # charge-one R^2 row n=0, two F^2 disks


def edge():
    """Quartic flux coefficient of exp[b(1-cos)] in physical flux f=tan(theta/2): 2b^2-2b."""
    b = Q(7)
    q = [Q(0), 2 * b, -2 * b]                               # 2b f^2/(1+f^2)
    assert q[2] + q[1] ** 2 / 2 == 2 * b * b - 2 * b        # relative 1-1/b
    # same thing at fixed ANGLE gives 1-1/(3b): the external field must be named
    q = [Q(0), b / 2, -b / 24]
    assert (q[2] + q[1] ** 2 / 2) / (b * b / 8) == 1 - 1 / (3 * b)
    # b int e^{-be} P de with P=1-e gives 1-1/b, and sqrt(e) gives sqrt(pi)/(2 sqrt b)
    e = np.linspace(0, 12, 400001) ** 2 / 7.
    w = np.exp(-7 * e)
    tz = lambda y: float(np.sum((y[1:] + y[:-1]) / 2 * np.diff(e)))
    close(7 * tz(w * (1 - e)), 1 - 1 / 7, 1e-6); close(7 * tz(w * np.sqrt(e)), gamma(1.5) / sqrt(7), 1e-6)


if __name__ == "__main__":
    ward_kernel(); print("Qbar kernel = functions of q: ok")
    for _ in range(5):
        data = helicities(); swy(*data)
    print("helicity/scalar components, (3.14)->(3.15), kappa, s^4, 4 pi^4 (two ways): ok")
    clifford(); rows(); graphs(); edge()
    print("Clifford trace, rows and tail, degrees, edge: ok")
