"""D139. Run with Python 3 and NumPy. UTF-8 CSV to standard output."""
from itertools import product

import numpy as np

ROOT = np.sqrt(2)
BASIS = np.array([[1, 0], [0, 1], [1, 1], [1, 1j]], complex)
BASIS[2:] /= ROOT
# Rows are bras, with the LR row first.
X = BASIS[2]
Y = BASIS[3].conj()
Z = BASIS[0]
PORTS = np.stack([np.stack((v, [-v[1].conjugate(), v[0].conjugate()]))
                  for v in (X, Y, Z)])
PORTS = np.stack((PORTS, PORTS[:, ::-1]), axis=1).reshape(6, 2, 2)
WEIGHTS = abs(BASIS @ PORTS[:, 0, :].T)**2


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)


def walk(psi, t, hopping):
    """Exact dispersion, evaluated in floating point. Overall phase omitted."""
    d = hopping * np.cos(2 * np.pi * np.arange(len(psi)) / len(psi))
    omega = np.sqrt(1 + d**2)
    wave = np.exp(-1j * t * d) * np.fft.fft(psi)
    b = -1j * np.sin(t * omega) / omega
    return np.fft.ifft(wave * (np.cos(t * omega) + d * b)), np.fft.ifft(wave * b)


def direct(psi, t, hopping, maps, mobile, bound):
    n = len(psi)
    h = 4 * np.eye(4*n, dtype=complex)
    for j, matrix in enumerate(PORTS[maps]):
        v = slice(2*j, 2*j+2)
        w = slice(2*n + 2*j, 2*n + 2*j+2)
        h[w, v] = matrix
        h[v, w] = matrix.conj().T
        k = 2*((j+1) % n)
        h[v, k:k+2] = h[k:k+2, v] = hopping * np.eye(2)
    val, vec = np.linalg.eigh(h)
    initial = np.zeros((4*n, 4), complex)
    initial[:2*n] = np.kron(psi[None, :], BASIS).T
    coeff = vec.conj().T @ initial
    for power in [1, 2]:
        moment = val**power @ abs(coeff)**2
        check(moment, moment[0])
        check(moment, 4 if power == 1 else 17 + 2*hopping**2)
    result = vec @ (np.exp(-1j*t*(val[:, None]-4))*coeff)
    check(result[:2*n], np.kron(mobile[None, :], BASIS).T)
    links = result[2*n:].reshape(n, 2, 4)
    check(links, bound[:, None, None] * (PORTS[maps] @ BASIS.T))
    check(np.sum(abs(links[:, 0])**2, axis=0), WEIGHTS[:, maps] @ abs(bound)**2)
    return val


def test_tagged_graph(n):
    # Hub, L, R, S in that order. Compare a single LR with a single LS.
    a = np.zeros((4*n, 4*n))
    for j in range(n):
        a[4*j, 4*j+1:4*j+4] = 1
        a[4*j, 4*((j+1) % n)] = 1
    a += a.T
    masks = [np.arange(4*n) % 4 == i for i in (2, 3)]
    spectra = []
    for k in (2, 3):
        adj = a.copy()
        adj[1, k] = adj[k, 1] = 1
        spectra.append(np.linalg.eigvalsh(adj))
        for target, mask in zip((2, 3), masks):
            check(adj[mask][:, ~mask].sum() - n, adj[1, target])
            check(adj[1, target], int(k == target))
    check(*spectra)


def main():
    rng = np.random.default_rng(139)
    print("N,J,t,input,bound,R0,R1,Rx,Ry,mean_z,se_z,rms_z,analytic_rms_z")
    for n in (8, 16, 32, 64, 128):
        test_tagged_graph(n)
        for j, t, split in product((0.5, 1., 1.5), (1, 2, 4, n/4), (False, True)):
            psi = np.zeros(n, complex)
            psi[:2] = [1, 1j] if split else [1, 0]
            psi /= np.linalg.norm(psi)
            mobile, bound = walk(psi, t, j)
            p = abs(bound)**2
            b = p.sum()
            check(b + np.vdot(mobile, mobile), 1)
            if b <= 1e-14:
                raise ValueError("Cannot normalise by near-zero binding")
            maps = rng.integers(6, size=(256, n))
            controls = np.concatenate((np.full((1, n), 4), np.full((1, n), 5), maps))
            readings = WEIGHTS[:, controls] @ p
            check((readings[0] + readings[1])/2, b/2)
            check(readings[:, 0] + readings[:, 1], b)
            if n <= 16:
                spectra = [direct(psi, t, j, m, mobile, bound) for m in controls[:3]]
                for vals in spectra[1:]:
                    check(spectra[0], vals)
            contrast = (readings[0, 2:] - readings[1, 2:]) / b
            row = [b, *readings[:, 0], contrast.mean(), contrast.std(ddof=1)/16,
                   np.sqrt(np.mean(contrast**2)), np.linalg.norm(p)/(np.sqrt(3)*b)]
            print(n, j, t, 'split' if split else 'site',
                  *(f'{v:.10g}' for v in row), sep=',')


if __name__ == '__main__':
    main()
