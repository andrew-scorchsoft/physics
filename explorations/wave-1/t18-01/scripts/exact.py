"""Exact rational quantum data. A complex d x d matrix is stored as a real
2d x 2d matrix of Fractions, so no floating point enters anywhere."""
from fractions import Fraction as Fr
import itertools, random
import numpy as np


def fr(x):
    """Fraction with plain Python integers (numpy ones would overflow)."""
    x = Fr(x)
    return Fr(int(x.numerator), int(x.denominator))


def cm(re, im=None):
    re = np.array(re, dtype=object)
    d = len(re)
    im = np.zeros((d, d), dtype=int) if im is None else np.array(im, dtype=object)
    m = np.empty((2 * d, 2 * d), dtype=object)
    for a in range(d):
        for b in range(d):
            m[a, b] = m[a + d, b + d] = fr(re[a][b])
            m[a, b + d] = -fr(im[a][b])
            m[a + d, b] = fr(im[a][b])
    return m


def eye(d):
    return cm(np.eye(d, dtype=int))


def J(d):
    return cm(np.zeros((d, d), dtype=int), np.eye(d, dtype=int))


def ev(rho, M):
    """Real part of Tr(rho M)."""
    return sum(rho[a, b] * M[b, a] for a in range(len(rho)) for b in range(len(rho))) / 2


def comm(A, B):
    return A.dot(B) - B.dot(A)


def anti(A, B):
    return A.dot(B) + B.dot(A)


def bracket(A, B):
    """-i[A,B], the quantum partner of the Poisson bracket {A,B}."""
    return -J(len(A) // 2).dot(comm(A, B))


def weyl3(A, B, C):
    s = 0
    for p in itertools.permutations((A, B, C)):
        s = s + p[0].dot(p[1]).dot(p[2])
    return s * Fr(1, 6)


def solve(M, rhs):
    """Exact Gauss-Jordan. Returns one solution or None (free variables = 0)."""
    M = [[Fr(x) for x in r] + [Fr(y)] for r, y in zip(M, rhs)]
    n = len(M[0]) - 1
    piv, r = [], 0
    for c in range(n):
        k = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        p = M[r][c]
        M[r] = [x / p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                q = M[i][c]
                M[i] = [x - q * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    if any(row[-1] != 0 for row in M[r:]):
        return None
    x = [Fr(0)] * n
    for i, c in enumerate(piv):
        x[c] = M[i][-1]
    return x


def inv(M):
    n = len(M)
    cols = [solve(M, [Fr(int(i == j)) for i in range(n)]) for j in range(n)]
    out = np.empty((n, n), dtype=object)
    for j in range(n):
        for i in range(n):
            out[i, j] = cols[j][i]
    return out


def rand_herm(d, rng, k=2):
    re = np.zeros((d, d), dtype=object)
    im = np.zeros((d, d), dtype=object)
    for a in range(d):
        re[a, a] = Fr(rng.randint(-k, k), 2)
        for b in range(a):
            re[a, b] = re[b, a] = Fr(rng.randint(-k, k), 2)
            x = Fr(rng.randint(-k, k), 2)
            im[a, b], im[b, a] = x, -x
    return cm(re, im)


def cayley(K):
    """Exact unitary (1-iK)(1+iK)^-1."""
    d = len(K) // 2
    iK = J(d).dot(K)
    return (eye(d) - iK).dot(inv(eye(d) + iK))


def dag(M):
    return M.T


def rand_state(d, rng):
    G = rand_herm(d, rng) + J(d).dot(rand_herm(d, rng))
    r = G.dot(dag(G)) + eye(d) * Fr(1, 3)
    return r * (1 / ev(r, eye(d)))


def random_case(d, seed, n=3):
    """n readings of one observable under exact unitary steps, mixed state."""
    rng = random.Random(seed)
    rho, A = rand_state(d, rng), rand_herm(d, rng)
    out, U = [], eye(d)
    for _ in range(n):
        out.append(dag(U).dot(A).dot(U))
        U = cayley(rand_herm(d, rng)).dot(U)
    return rho, out


def thermal_case(seed, d=3, n=3):
    """Gibbs state with e^-beta = 1/2 on levels 0..d-1, evolved by equal
    times with e^{-it} = (3-4i)/5. Exact KMS data."""
    rng = random.Random(seed)
    p = [Fr(1, 2) ** k for k in range(d)]
    z = sum(p)
    rho = cm(np.diag([x / z for x in p]))
    A = rand_herm(d, rng)
    re, im, a, b = [], [], Fr(1), Fr(0)
    for _ in range(d):
        re.append(a); im.append(b)
        a, b = (3 * a + 4 * b) / 5, (3 * b - 4 * a) / 5
    U = cm(np.diag(re), np.diag(im))
    out, V = [], eye(d)
    for _ in range(n):
        out.append(dag(V).dot(A).dot(V))
        V = U.dot(V)
    return rho, out


def data(rho, A):
    """Everything up to three points. T is the plain (uncentred) Weyl moment."""
    n = len(A)
    R = range(n)
    br = {(i, j): bracket(A[i], A[j]) for i in R for j in R}
    return dict(
        mu=[ev(rho, a) for a in A],
        M2={(i, j): ev(rho, anti(A[i], A[j])) / 2 for i in R for j in R},
        M3={(i, j, k): ev(rho, weyl3(A[i], A[j], A[k])) for i in R for j in R for k in R},
        Om={(i, j): ev(rho, br[i, j]) for i in R for j in R},
        K={(i, j, k): ev(rho, anti(br[i, j], A[k])) / 2 for i in R for j in R for k in R},
        L={(i, j, k): ev(rho, bracket(br[i, j], A[k])) for i in R for j in R for k in R},
    )
