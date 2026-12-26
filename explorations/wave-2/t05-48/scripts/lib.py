"""Shared pieces for T05-48. Real coordinates: a qubit state is (1, a) in R^4, a ball state is (1, b) in R^(d+1)."""
import numpy as np

I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], complex)
SY = np.array([[0, -1j], [1j, 0]])
SZ = np.array([[1, 0], [0, -1]], complex)
PAULI = [I2, SX, SY, SZ]


def rot(i, d=3):
    """Rotation generator r_i on R^4 (Bloch vector turns about axis i)."""
    r = np.zeros((4, 4))
    j, k = (i + 1) % 3, (i + 2) % 3
    r[1 + k, 1 + j], r[1 + j, 1 + k] = 1, -1
    return r


def boost(n):
    """Generator beta_n on R^(d+1): (t, b) -> (n.b, t n)."""
    n = np.asarray(n, float)
    B = np.zeros((len(n) + 1,) * 2)
    B[0, 1:] = n
    B[1:, 0] = n
    return B


def spin(R):
    """Embed a d x d matrix as acting on the ball coordinates only."""
    d = len(R)
    M = np.zeros((d + 1, d + 1))
    M[1:, 1:] = R
    return M


def coupling(C, D, axis=2):
    """X_axis(C + iD) = r_axis x C + beta_axis x D."""
    e = np.zeros(3)
    e[axis] = 1
    return np.kron(rot(axis), C) + np.kron(boost(e), D)


def Jstd(d, sign=1):
    """Complex structure on the space orthogonal to the first axis of R^d (d odd)."""
    J = np.zeros((d, d))
    for k in range(1, d - 1, 2):
        J[k + 1, k], J[k, k + 1] = sign, -sign
    return J


def sphere(rng, n, d):
    v = rng.normal(size=(n, d))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def vec(b):
    return np.hstack([np.ones((len(b), 1)), b])
