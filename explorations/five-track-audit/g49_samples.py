"""Check retained samples, the ADHM basis and a shifted gradient against the G49 sampler."""

import numpy as np, sys, math
from pathlib import Path

repo = Path(__file__).resolve().parents[2]
folder = repo / "papers/gravity/gravity-49/reviews/audit-v4"
paths = sorted(folder.glob("mc*.npz"))
assert len(paths) == 12
for group in (paths[:6], paths[6:], paths):
    x = np.concatenate(
        [
            np.stack((d["weights"], np.sqrt(d["h4"] * 3840)))
            for d in map(np.load, group)
        ],
        axis=1,
    )
    w = x[0]
    rsq = x[1].real
    print("paths", len(w), "mean", w.mean())
    if group == paths:
        assert len(w) == 4128 and abs(w.mean() - 1.49851800849) < 1e-9
    print(
        "moments",
        [
            (
                np.average((rsq / 16) ** n, weights=w)
                / math.prod(range(3, 2 * n + 2, 2))
            ).item()
            for n in range(1, 5)
        ],
    )
    # Average directions directly using Gauss-Legendre, not sinh.
    t, v = np.polynomial.legendre.leggauss(96)
    for h in (2, 4, 6, 8, 12, 16, 20):
        a = w * (np.exp(h * np.sqrt(rsq[:, None]) * t / 16 - h * h / 32) @ v) / 2
        print(
            h, a.sum() / w.sum(), np.linalg.norm(a, 1) ** 2 / np.linalg.norm(a, 2) ** 2
        )
sys.path.insert(0, str(folder))
import newmc as m

x = np.random.default_rng(222).standard_normal((8, 44))


def explicit(x):
    raw = m.quad(x)[:24].view(complex).real.reshape(3, 4) * 4
    a, _, w = m.split(x)
    z1, z2 = np.einsum(
        "mij,md->dij", (a @ m.T[:3].reshape(3, 4)).reshape(4, 2, 2), m.sig[:, 0, :]
    )
    z2 = z2.T.conj()
    comm = lambda p, q: p @ q - q @ p
    real = (
        comm(z1, z1.T.conj())
        + comm(z2, z2.T.conj())
        + np.outer(w[0], w[0].conj())
        - np.outer(w[1], w[1].conj())
    )
    comp = comm(z1, z2) + np.outer(w[0], w[1].conj())
    ref = raw @ m.T.reshape(4, 4)
    ref = ref.reshape(3, 2, 2)
    return np.max(abs(real - ref[2])), np.max(abs(comp - (ref[0] - 1j * ref[1]) / 2))


errors = np.max(list(map(explicit, x)), axis=0)
print("ADHM max discrepancy", errors)
assert max(errors) < 1e-11


def shift(x, h=8):
    # Shift the identity component in the colour basis directly.
    b = np.array([m.quad(y) for y in x])
    b[:, 22] -= h / 4 / np.sqrt(2)
    return np.sum(b * b, axis=1) - np.log(np.abs(m.get(x, True)[0]))


grad = m.get(x)[1]
grad[:, 36:] -= x[:, 36:] * np.tile([1, 1, -1, -1], 2)
for e in (1e-4, 1e-5, 1e-6):
    gfd = np.array(
        [(shift(x + e * t) - shift(x - e * t)) / (2 * e) for t in np.eye(44)]
    ).T
    print("gradient", e, np.max(abs(gfd - grad)))

assert np.max(abs(gfd - grad)) < 2e-5
