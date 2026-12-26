"""Reproduce published numbers from Bednorz, Bednorz and Belzig, arXiv:1308.4239."""
import itertools
import numpy as np
from exact import *


def kron(*ms):
    r = np.array([[1]], dtype=complex)
    for m in ms:
        r = np.kron(r, m)
    return r


def main():
    X, Y, Z, I = (np.array(m, dtype=complex) for m in
                  ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]], [[1, 0], [0, 1]]))
    # Eqs. 4-6: GHZ state, A = X_a, B_a = C Y_a, C = YYY
    v = np.zeros(8); v[0] = v[7] = 2**-.5
    on = lambda s, a: kron(*[s if i == a else I for i in range(3)])
    A = [on(X, a) for a in range(3)]
    C = kron(Y, Y, Y)
    B = [C @ on(Y, a) for a in range(3)]
    E = lambda M: (v @ M @ v).real
    zero = [E((A[a] + B[a]) @ (A[a] + B[a])) for a in range(3)]
    AAA, BBB = E(A[0] @ A[1] @ A[2]), E(B[0] @ B[1] @ B[2])
    print('  GHZ: <(A+B)^2> =', np.round(zero, 12), ' <AAA>, <BBB> =', round(AAA, 12), round(BBB, 12))
    assert np.allclose(zero, 0) and np.isclose(AAA, 1) and np.isclose(BBB, 1)
    # Eq. 9: Mermin-Peres square, fourth moments
    M = [[kron(X, I), kron(X, X), kron(I, X)], [-kron(X, Z), kron(Y, Y), -kron(Z, X)],
         [kron(I, Z), kron(Z, Z), kron(Z, I)]]
    S = sum(M[0][j] @ M[1][j] @ M[2][j] for j in range(3)) - sum(M[i][0] @ M[i][1] @ M[i][2] for i in range(3))
    assert np.allclose(S, S[0, 0] * np.eye(4))
    print('  Mermin-Peres: |S| =', abs(S[0, 0].real), ' classical limit', round(3 * 3**.5, 4))
    assert np.isclose(abs(S[0, 0]), 6)
    # Eq. 11: the N x N determinant is quoted as negative for N >= 10
    def det(N):
        m = [[Fr(0)] * (N + 1) for _ in range(N + 1)]
        for n in range(N + 1):
            m[n][n] = Fr(2 * n + 1, 2)**2
            if n < N:
                m[n][n + 1] = m[n + 1][n] = -Fr((n + 1)**2, 2)
        a, b = Fr(1), m[0][0]
        for n in range(1, N + 1):
            a, b = b, m[n][n] * b - m[n][n - 1]**2 * a
        return b
    first = next(N for N in range(1, 30) if det(N) < 0)
    z = np.array([.83, .42, .27, .18, .13, .09, .07, .05, .03, .02, .01])
    n = np.arange(11)
    lhs, rhs = np.sum(n[1:]**2 * z[1:] * z[:-1]), np.sum(z**2 * (n + .5)**2)
    print('  Inequality (11): first negative determinant at N =', first, '; quoted state gives', round(lhs, 4), '>', round(rhs, 4))
    assert first == 10 and lhs > rhs


if __name__ == '__main__':
    main()
