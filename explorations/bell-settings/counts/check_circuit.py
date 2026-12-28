"""D119. Compare both ancilla readouts with effects from direct spin spectra."""
from math import pi
import numpy as np

H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)


def spectral(axis, n, period, tie):
    """Build J from single-site Pauli operators, independently of the counter."""
    J = sum(np.kron(np.kron(np.eye(2**i), axis), np.eye(2**(n-i-1)))
            for i in range(n)) / 2
    m, vectors = np.linalg.eigh(J)
    cosines = np.cos(2*pi*m/period)
    f = np.where(abs(cosines) < 1e-12, tie, np.sign(cosines))
    return (vectors*f) @ vectors.T


def controlled_arm(n, period, tie, b):
    """Columns are all input basis states. Rows include both selector values."""
    size = 2**n
    k = np.array([n - i.bit_count() for i in range(size)])  # zero means plus
    r = (4*k - 2*n) % (4*period)
    signs = np.where((period < r) & (r < 3*period), -1, 1)
    signs[(r == period) | (r == 3*period)] = tie
    basis = H
    for _ in range(n-1):
        basis = np.kron(basis, H)

    phi = pi/6
    idle = np.vstack((np.eye(size), np.zeros((size, size))))
    arm = idle.astype(complex)
    for step in range(3):
        x, z = H @ arm.reshape(2, -1)
        x = basis @ (signs[:, None] * (basis @ x.reshape(size, size)))
        z = b * signs[:, None] * z.reshape(size, size)
        arm = H @ np.stack((x.ravel(), z.ravel()))
        if step < 2:
            arm *= np.exp(1j*phi*np.array([[1], [-1]]))
    return idle, arm.reshape(idle.shape), np.exp(-2j*phi)


def effect(idle, arm, outcome):
    amplitude = (idle + outcome*arm)/2  # prepare |+>, read X, keep selector
    return amplitude.conj().T @ amplitude


if __name__ == '__main__':
    # n=1, L=4 gives A=B=I. The omitted phase must change Pr(+) to 3/4.
    idle, bare, phase = controlled_arm(1, 4, 1, 1)
    np.testing.assert_allclose(effect(idle, bare, 1), .75*np.eye(2), atol=1e-13)
    worst = count = 0
    for n, period in [(1, 4), (3, 6), (4, 4), (5, 5), (6, 3), (7, 6)]:
        for tie in (-1, 1):
            A = spectral(np.array([[0, 1], [1, 0]]), n, period, tie)
            B = spectral(np.diag([1, -1]), n, period, tie)
            if n == 5:
                assert np.linalg.norm(A @ B - B @ A) > 1
            for b in (-1, 1):
                C = A + b*B
                D = .75*C - C @ C @ C/16
                idle, bare, phase = controlled_arm(n, period, tie, b)
                for outcome in (-1, 1):
                    got = effect(idle, phase*bare, outcome)
                    target = (np.eye(2**n) + outcome*D.T)/2
                    worst = max(worst, np.linalg.norm(got-target, 'fro'))
                    count += 1
    print(f'{count} effects, largest Frobenius error {worst:.3g}')
    assert worst < 1e-11
