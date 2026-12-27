"""D89. Try to hide coherence in one shared channel. Run with NumPy."""
import numpy as np


def channel(m, r, rng=None):
    # One vacuum, then m alternatives (e.g. orthogonal pairs).
    # Random residual Stinespring isometry, or loss to the common vacuum.
    d = m + 1
    ks = np.zeros((d, d, d), complex)
    ks[0] = np.diag([1.] + [r] * m)
    if rng is None:
        ks[1:, 0, 1:] = np.eye(m)
    else:
        a = rng.normal(size=(m*d, m, 2))
        q, _ = np.linalg.qr(a[..., 0] + 1j*a[..., 1])
        ks[1:, :, 1:] = q.reshape(m, d, m)
    ks[1:] *= np.sqrt(1-r*r)
    assert np.allclose(np.einsum('kji,kjl->il', ks.conj(), ks), np.eye(d))
    assert np.allclose(np.einsum('kji,k->ji', ks[:, :, 1:], ks[:, 0, 0].conj()),
                       r*np.eye(d)[:, 1:])
    assert np.allclose(ks[:, 1:, 0], 0.)
    return ks


def test(ks, probe):
    # pure amplitude matrix, helper row by input column
    h, d = probe.shape
    out = (probe @ ks.transpose(0, 2, 1)).reshape(-1, h*d)
    rho = out.T @ out.conj()
    assert np.isclose(np.trace(rho), 1)
    pt = rho.reshape(h, d, h, d).transpose(2, 1, 0, 3).reshape(h*d, h*d)
    neg = -np.minimum(0., np.linalg.eigvalsh(pt)).sum()
    if h*d < 120:
        # Different transpose and norm.
        alt = np.block([[rho[i*d:i*d+d, j*d:j*d+d].T
                         for j in range(h)] for i in range(h)])
        assert np.isclose(neg, (np.linalg.svd(alt, compute_uv=False).sum()-1)/2)
    return neg


def alternatives(m):
    return np.eye(m+1)[1:]/np.sqrt(m)


def qubit(m, p=.5):
    return np.diag([np.sqrt(p), np.sqrt(1-p)]) @ np.eye(m+1)[:2]


if __name__ == '__main__':
    rng = np.random.default_rng(891)
    r = .3
    print('m, qubit, full Choi, alternatives, log2(1+2N) on alternatives')
    for m in (1, 2, 4, 8, 16, 32):
        ks = channel(m, r)
        c = test(ks, np.eye(m+1)/np.sqrt(m+1))
        a = test(ks, alternatives(m))
        b = test(ks, qubit(m))
        print(m, *(round(n, 7) for n in (b, c, a, np.log2(1+2*a))))
    for m in (2, 4, 8):
        ks = channel(m, r)
        pmax, bmax = max(((p, test(ks, qubit(m, p))) for p in np.linspace(0, 1, 101)),
                         key=lambda x:x[1])
        print('m, best vacuum weight on grid, qubit N', m, pmax, round(bmax, 7))
        trial = []
        for _ in range(250):
            kl = channel(m, r, rng)
            trial.append([test(kl, qubit(m)), test(kl, alternatives(m))])
        print('random residual isometries, minima (qubit, alternatives)', np.min(trial, axis=0))
