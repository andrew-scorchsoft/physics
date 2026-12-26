"""Independent one-loop check of the gauge dependence of the TT graviton propagator.

g = delta + kappa h, kappa^2 = 16 pi G, Euclidean, S = -(1/16 pi G) int sqrt(g) R,
gauge fixing (1/2 alpha) F^2, F_m = d^n h_mn - (1+beta)/4 d_m h.
Low-momentum result: G_TT = 1/p^2 - A G ln p^2 + ...   This script returns A(alpha, beta)
from the logarithmic divergence of the graviton and ghost bubbles (tadpoles have no log).
Nothing here is taken from the papers it is compared with.
"""
import itertools
import numpy as np

I4 = np.eye(4)
B = []
for i in range(4):
    for j in range(i, 4):
        E = np.zeros((4, 4))
        E[i, j] = E[j, i] = 1.0 if i == j else 1 / np.sqrt(2)
        B.append(E)
B = np.array(B)                                     # orthonormal symmetric basis, 10
EXT = np.zeros((4, 4))
EXT[0, 1] = EXT[1, 0] = 1.0                         # TT for p along axis 3, tree term = p^2


def gam(h, k):
    """Linearised Christoffel G_{l,mb} for h e^{ikx}, without the factor i."""
    return 0.5 * (np.einsum('m,lb->lmb', k, h) + np.einsum('b,lm->lmb', k, h)
                  - np.einsum('l,mb->lmb', k, h))


def bil(X, Y, g1=I4, g2=I4, g3=I4):
    """g1^{mn} g2^{al} g3^{bs} (X_{l,mb} Y_{s,na} - X_{l,mn} Y_{s,ab})"""
    return (np.einsum('mn,al,bs,lmb,sna->', g1, g2, g3, X, Y, optimize=True)
            - np.einsum('mn,al,bs,lmn,sab->', g1, g2, g3, X, Y, optimize=True))


def L3(a, X, Y):
    """Cubic part of sqrt(g) R: field a from the prefactor, X and Y from derivatives."""
    return (0.5 * np.trace(a) * bil(X, Y) - bil(X, Y, g1=a) - bil(X, Y, g2=a) - bil(X, Y, g3=a))


def tensors():
    """V[b,c] = sum T[b,c,(i,m),(j,n)] k_i^m k_j^n and the quadratic form."""
    ek = np.eye(4)
    Gs = np.array([[gam(b, e) for e in ek] for b in B])
    Ge = np.array([gam(EXT, e) for e in ek])
    T = np.zeros((10, 10, 3, 4, 3, 4))
    # legs: 0 external, 1 = b, 2 = c. Factor i*i = -1, and S = -L, so S3 = +L3(no i).
    def add(pref, X, Y, f):
        for m in range(4):
            for n in range(4):
                f(m, n, L3(pref, X[m], Y[n]))
    for b in range(10):
        for c in range(10):
            f = {0: (EXT, Ge), 1: (B[b], Gs[b]), 2: (B[c], Gs[c])}
            for i, j, l in itertools.permutations(range(3)):
                for m in range(4):
                    for n in range(4):
                        T[b, c, j, m, l, n] += L3(f[i][0], f[j][1][m], f[l][1][n])
    # quadratic: S2 = -L2, momenta k and -k: i k * (-i k) = +kk, so K = -(bil + sym)
    K = np.zeros((10, 10, 4, 4))
    for b in range(10):
        for c in range(10):
            for m in range(4):
                for n in range(4):
                    K[b, c, m, n] = -(bil(Gs[b][m], Gs[c][n]) + bil(Gs[c][n], Gs[b][m]))
    return T, K


T, K = tensors()


def pieces(beta, qs, n_eps=32, r=0.3):
    """Fourth-order Taylor coefficient in p of the bubbles, split by powers of alpha."""
    eps = r * np.exp(2j * np.pi * np.arange(n_eps) / n_eps)
    N = len(qs)
    q = np.repeat(qs[:, None, :], n_eps, 1).reshape(-1, 4).astype(complex)
    p = np.zeros_like(q)
    p[:, 3] = np.tile(eps, N)
    k2 = -(p + q)
    k = np.stack([p, q, k2], 1)
    V = np.einsum('bcimjn,zim,zjn->zbc', T, k, k, optimize=True)
    trB = np.trace(B, axis1=1, axis2=2)

    def prop(k):
        K0 = np.einsum('bcmn,zm,zn->zbc', K, k, k)
        F = np.einsum('zn,bmn->zmb', k, B) - (1 + beta) / 4 * np.einsum('zm,b->zmb', k, trB)
        gf = np.einsum('zmb,zmc->zbc', F, F)
        d1, d2 = np.linalg.inv(K0 + gf), np.linalg.inv(K0 + gf / 2)
        return 2 * d1 - d2, d2 - d1               # D = D0 + alpha D1, exactly
    a, b = prop(q), prop(k2)
    out = np.zeros((3, len(q)), complex)
    for i in (0, 1):
        for j in (0, 1):
            # legs: V[b,c] with b carrying q, c carrying k2
            out[i + j] += -0.5 * np.einsum('zbc,zbd,zde,zce->z', V, a[i], V, b[j], optimize=True)

    # ghosts: cbar_m [d^n d_h(c)_mn - (1+beta)/4 d_m tr d_h(c)], momentum k for c
    def M0(k):
        k2_ = np.einsum('zm,zm->z', k, k)
        kk = np.einsum('zm,zn->zmn', k, k)
        return k2_[:, None, None] * I4 + (1 - (1 + beta) / 2) * kk      # = -(d d)

    def M1(kc, kout):
        # delta h_mn = c^r d_r e_mn + e_rn d_m c^r + e_mr d_n c^r, then F acts with kout
        dh = (np.einsum('zr,mn->zmnr', p, EXT) + np.einsum('zm,rn->zmnr', kc, EXT)
              + np.einsum('zn,mr->zmnr', kc, EXT))
        tr = np.einsum('zmmr->zr', dh)
        return np.einsum('zn,zmnr->zmr', kout, dh) - (1 + beta) / 4 * np.einsum('zm,zr->zmr', kout, tr)
    # c enters with q, leaves with q+p; the second vertex has external momentum -p
    g_q, g_k = np.linalg.inv(M0(q)), np.linalg.inv(M0(p + q))
    v1 = M1(q, p + q)
    p = -p
    v2 = M1(-p + q, q)
    out[0] += np.einsum('zab,zbc,zcd,zda->z', g_k, v1, g_q, v2, optimize=True)
    out = out.reshape(3, N, n_eps)
    return (out * eps ** -4).mean(-1).real        # Taylor coefficient of eps^4


def sphere():
    """Product rule on S^3, exact for polynomials far above the degree needed."""
    nt, nz, nf = 10, 8, 12
    i = np.arange(1, nt + 1)
    t, wt = np.cos(i * np.pi / (nt + 1)), np.sin(i * np.pi / (nt + 1)) ** 2
    z, wz = np.polynomial.legendre.leggauss(nz)
    f = 2 * np.pi * (np.arange(nf) + .5) / nf
    pts, w = [], []
    for a, wa in zip(t, wt):
        for b, wb in zip(z, wz):
            for c in f:
                s, q = np.sqrt(1 - a * a), np.sqrt(1 - b * b)
                pts.append([s * q * np.cos(c), s * q * np.sin(c), s * b, a])
                w.append(wa * wb)
    w = np.array(w)
    return np.array(pts), w / w.sum()


def A_coeffs(beta):
    """[A0, A1, A2] with A = A0 + A1 alpha + A2 alpha^2 (A = -C/pi)."""
    pts, w = sphere()
    tot = np.zeros(3)
    for part in np.array_split(np.arange(len(pts)), 4):
        tot += pieces(beta, pts[part]) @ w[part]
    return -tot / np.pi


def published(beta):
    """Eq. for A_h in 2102.02217, appendix on gauge dependence (= A_TT in 2606.19321)."""
    b, D = beta, np.pi * (beta - 3) ** 4
    return np.array([-(43*b**4 - 406*b**3 + 312*b**2 + 1926*b - 2547) / (120 * D),
                     (9*b**4 - 90*b**3 + 320*b**2 - 630*b + 519) / (24 * D),
                     (3*b**4 - 36*b**3 + 162*b**2 - 324*b + 259) / (12 * D)])


if __name__ == "__main__":
    print("coefficients of 1, alpha, alpha^2 in pi*A: ours | published")
    for b in (1.0, 0.0, -1.0, 2.0, -4.0, 6.0):
        print("beta=%5.1f" % b, np.round(np.pi * A_coeffs(b), 8), "|", np.round(np.pi * published(b), 8))
