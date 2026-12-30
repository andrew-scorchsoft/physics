import numpy as np
from newmc import *

G = []
for m in range(4):
    b = kr(sig[m], np.eye(4))
    G.append(np.block([[np.zeros((8, 8)), b], [b.T, np.zeros((8, 8))]]))
for s in S:
    G.append(
        np.block([[kr(ep, s), np.zeros((8, 8))], [np.zeros((8, 8)), -kr(ep, s.conj())]])
    )
for i, a in enumerate(G):
    for j, b in enumerate(G):
        assert np.allclose(a @ b.conj().T + b @ a.conj().T, 2 * np.eye(16) * (i == j))
print("10D chiral Clifford check passed")
rng = np.random.default_rng(7)
xx = rng.normal(size=(4, 44))
for x in xx:
    a, h, w = split(x)
    M = linear(x)
    assert np.allclose(M, -M.T)
    assert np.allclose(pf(M) ** 2, np.linalg.det(M))
    assert np.allclose(quad(x) @ quad(x), get(x[None], True)[1][0])
    assert np.allclose(
        np.sum(quad(x)[:24].reshape(3, 8)[:, 6] ** 2) * 32,
        np.sum(E("di,cde,ei->c", w.conj(), T[:3] * np.sqrt(2), w) ** 2),
    )
    # U(2) covariance
    U = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))[0]
    D = E("aij,bji->ab", T, U @ T @ U.conj().T).real
    wi = w @ U.T
    y = np.r_[
        (a @ D[:3, :3].T).ravel(), (h @ D.T).ravel(), wi.real.ravel(), wi.imag.ravel()
    ]
    assert np.allclose(quad(x) @ quad(x), quad(y) @ quad(y))
    assert np.allclose(pf(linear(x)), pf(linear(y)))
print("Pfaffian, trace insertion and gauge symmetry checks passed")
u, g = get(xx)
fd = np.array([(get(xx + t * 1e-5)[0] - get(xx - t * 1e-5)[0]) / 2e-5 for t in eye]).T
print("Max absolute gradient discrepancy", np.max(np.abs(g - fd)))
assert np.allclose(g, fd, atol=1e-6)
assert np.allclose(np.sum(g * xx, axis=1), 4 * get(xx, True)[1] - 36)
import heavy

assert np.allclose(g, heavy.get(xx)[1])
assert np.allclose(u, heavy.get(xx)[0])
print("Gradient and homogeneity checks passed")
