"""Cross-check the central-chi Pfaffian using the D306 reduction pencil.

Python 3.10+ and NumPy. By default run from the D381 directory in a checkout.
Otherwise pass the absolute path to g49-physical-action/code/reduction as argv[1].
This verifies examples of the algebra, not a general identity or a choice of cycle.
"""
from pathlib import Path
import sys
import numpy as np

directory = (Path(sys.argv[1]) if len(sys.argv) > 1 else
             Path(__file__).resolve().parents[2]/"g49-physical-action"/"code"/"reduction")
sys.path.insert(0, str(directory))
import zm

# D306 code/cross_check_actions.py, RED convention
coeffs = {"ll": 1, "tt": 1, "a": -1, "m": -2, "1": -1j, "2": -1j}


def reduce_matrix(C, p, i):
    # Input entries are small Gaussian integers. The integer elimination
    # below has intermediate products less than 2*p^3, fitting signed int64.
    assert np.all(C.real == np.rint(C.real)) and np.all(C.imag == np.rint(C.imag))
    assert np.max(np.abs(C)) < 1000
    return (C.real.astype("int64")+i*C.imag.astype("int64")) % p


def pfaffian(M, p):
    assert np.all((M+M.T) % p == 0)
    ans = 1
    while len(M):
        if not M[0].any():
            return 0
        j = M[0].nonzero()[0][0]
        if j != 1:
            M[[1, j]] = M[[j, 1]]
            M[:, [1, j]] = M[:, [j, 1]]
            ans = -ans
        a = int(M[0, 1])
        ans = ans*a % p
        T = M[0:2, 2:]
        Q = np.outer(T[1], T[0])
        M = (M[2:, 2:]+(Q-Q.T)*pow(a, -1, p)) % p
    return ans


def determinant(M, p):
    ans = 1
    while len(M):
        if not M[0].any():
            return 0
        j = M[0].nonzero()[0][0]
        if j:
            M[:, [0, j]] = M[:, [j, 0]]
            ans = -ans
        a = int(M[0, 0])
        ans = ans*a % p
        M = (M[1:, 1:]-np.outer(M[1:, 0], M[0, 1:])*pow(a, -1, p)) % p
    return ans


def check(k, p, i):
    ix = zm.Idx(k)
    # Traceless theta in matrix units. The last diagonal is minus the
    # sum of the others. Keep all lambda and mixed rows in the full pencil.
    Q = np.eye(k*k)[:-1]
    Q[:, -1] = -np.eye(k).flatten()[:-1]
    P = np.eye(ix.n)
    J = ix.sl("th")
    P = np.vstack([P[:J.start, :], np.kron(np.eye(8), Q)@P[J, :], P[J.stop:, :]])
    rng = np.random.default_rng(271828183)
    nonzero = 0
    for index in range(10):
        chi, a, w, wbar = zm.rnd(k, rng)
        if index % 3 == 0:
            w.fill(0)
            wbar.fill(0)
            w[0, 0] = wbar[0, 0] = 1
        m = index+1
        chi.fill(0)
        chi[0] = np.eye(k)*m
        K = sum(coeffs[n]*v for n, v in zm.structures(ix, chi, a, w, wbar).items())
        value = pfaffian(reduce_matrix(P@(K-K.T)@P.T, p, i), p)

        def adj(x):
            return np.kron(x, np.eye(k))-np.kron(np.eye(k), x.T)
        D = sum(np.kron(g, adj(x)[:-1]@Q.T) for x, g in zip(a, zm.sig))
        d = determinant(reduce_matrix(D, p, i), p)
        G = wbar@w.T
        T2 = G.trace()**2-4*(G[0, 0]*G[1, 1]-G[0, 1]*G[1, 0])
        assert T2 == int(T2.real)
        expected = pow(d, 4, p)*pow(2*m, 4*k-4, p)*int(T2.real)**2 % p
        assert value == expected
        nonzero += int(value != 0)
    assert nonzero >= 8
    print(f"PASS D306 full pencil at k={k}, modulus {p}, nonzero tests {nonzero}/10")


if __name__ == "__main__":
    for p, i in [(65537, 256), (1009, 469)]:
        assert (i**2+1) % p == 0
        for k in (2, 3, 4):
            check(k, p, i)
