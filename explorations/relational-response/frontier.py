"""D270 exploratory supporting points for a finite clock and battery.

OpenAI Codex. See FRONTIER.md for the numerical upper bound and limitations.
"""
import numpy as np


def matrices(n, amplitudes):
    """Coordinates ordered (input clock b, occupied battery i, output clock k)."""
    r = np.abs(np.asarray(amplitudes))
    if n < 2 or r.ndim != 1 or not np.isclose(r @ r, 1, atol=1e-13, rtol=0):
        raise ValueError("Need n >= 2 and normalised battery amplitudes.")
    occupied = np.flatnonzero(r)
    b, i, k = (a.ravel() for a in np.meshgrid(
        np.arange(n), occupied, np.arange(n), indexing="ij"))

    def same(labels):
        return labels[:, None] == labels[None, :]

    weight = np.outer(r[i], r[i]) / n**2
    date = weight * same(i + b) * same(k) * np.sinc((b[:, None] - b) / n)
    survival = weight * same(i) * same(k - b)
    return date, survival


def solve(n, amplitudes, lam, tol=1e-12, limit=20000):
    """Return P, G, numerical upper gap in P + lam G, and x[b,i,k].

    Only occupied i appear in x, in increasing order. Dense, for small cases.
    """
    if lam < 0 or not np.isfinite(lam):
        raise ValueError("Need a finite nonnegative survival weight.")
    date, survival = matrices(n, amplitudes)
    score = date + lam * survival
    x = np.full(len(score), 1 / np.sqrt(n))
    columns = len(x) // n
    for step in range(limit):
        ax = (score @ x).reshape(columns, n)
        new_x = (ax / np.linalg.norm(ax, axis=1, keepdims=True)).ravel()
        if ((step % 10 == 0 and np.max(np.abs(new_x - x)) < tol / 10)
                or step == limit - 1):
            mu = np.sum(x.reshape(columns, n) * ax, axis=1)
            slack = np.diag(np.repeat(mu, n)) - score
            shift = max(0., -np.linalg.eigvalsh(slack)[0])
            gap = columns * shift
            if gap <= tol:
                return x @ date @ x, x @ survival @ x, gap, x.reshape(n, -1, n)
        x = new_x
    raise RuntimeError(f"Gap {gap:g} after {limit} iterations exceeds {tol:g}")


def propagate_uniform(x):
    """Check a uniform contiguous battery directly in the pointer basis."""
    n, length, _ = x.shape
    nodes, weights = np.polynomial.legendre.leggauss(24)
    j = np.arange(n)
    centres = 2 * np.pi * j / n
    phases = (centres[:, None] + nodes * np.pi / n).ravel()
    hand = np.exp(-1j * np.outer(phases, j)) / np.sqrt(n)
    output = np.zeros((len(phases), n, length + 2*(n-1), n), complex)
    for b, i, k in np.ndindex(x.shape):
        # The incoming battery starts at level n-1. Keep its final level.
        coeff = x[b, i, k] * np.exp(1j * centres * (b-k)) / np.sqrt(n * length)
        output[:, k, n-1+i+b-k, :] += hand[:, b, None] * coeff
    prior = np.tile(weights / (2*n), n)
    guess = np.sum(abs(output)**2, axis=(1, 2))
    correct = guess[np.arange(len(phases)), np.repeat(j, len(nodes))]
    overlap = np.einsum('tk,tkij->tij', hand.conj(), output)
    return prior @ correct, prior @ np.sum(abs(overlap)**2, axis=(1, 2))


def check():
    for lam in (0.125, 0.5, 2.0):
        # With two equally occupied levels the optimal rotation has
        # h cos(2 theta) = lam sin(theta), h = sinc(1/2).
        h = 2 / np.pi
        theta = np.arcsin(2 * h / (np.hypot(lam, np.sqrt(8) * h) + lam))
        exact = [0.5 + np.sin(2 * theta) / (2 * np.pi), (1 + np.cos(theta)) / 2]
        p, g, gap, _ = solve(2, np.ones(2) / np.sqrt(2), lam)
        np.testing.assert_allclose([p, g], exact, atol=2e-10, rtol=0)
        print(f"binary  lambda={lam:g}  P={p:.12f}  G={g:.12f}  gap={gap:.3g}")

    n, length = 3, 4
    r = np.ones(length) / np.sqrt(length)
    d = np.arange(1, n)
    endpoint = 1/n + 2/n**2 * np.sum((n-d) * np.sinc(d/n) * (1-d/length))
    np.testing.assert_allclose(solve(n, r, 0)[0], endpoint, atol=1e-13, rtol=0)
    for lam in (0.25, 1., 4.):
        p, g, gap, x = solve(n, r, lam)
        np.testing.assert_allclose(np.sum(x*x, axis=-1), 1., atol=1e-14, rtol=0)
        np.testing.assert_allclose(propagate_uniform(x), [p, g], atol=1e-12, rtol=0)
        assert 1/n < p < endpoint and 0 < g < 1
        print(f"N=3 L=4  lambda={lam:g}  P={p:.12f}  G={g:.12f}  "
              f"bits={(1-g)*np.log2(n):.12f}  gap={gap:.3g}")


if __name__ == "__main__":
    check()
