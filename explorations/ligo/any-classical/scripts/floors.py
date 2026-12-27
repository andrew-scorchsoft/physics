"""Least heating of a many-body solid when gravity can't entangle, whatever links the noise has.

Units: G = hbar = mass of a region = spacing = 1, so heat per kilogram comes out in G hbar/a^3.
Small displacements x. Newton's pull is K, the noise is a force-diffusion matrix D (any links between regions).
Divide by root masses: k = M^-1/2 K M^-1/2, d = M^-1/2 D M^-1/2. Heating power = tr(d)/2.

No entanglement across a cut (A|B) means d +- i W >= 0, W = [[0, k_AB], [-k_BA, 0]].
Lower bound: for one cut the least tr(d)/2 is exactly the sum of singular values of k_AB (Theorem 1 in PROOF.md).
Upper bound: each region measured on its own, results broadcast: d = q + k q^-1 k / 4, least tr(d)/2 =
             (1/2) sum over regions of tr sqrt[(k^2) block]. This is local operations and classical messages.
"""
import itertools
import numpy as np

EYE = np.eye(3)


def positions(kind, n):
    g = np.array(list(itertools.product(range(n), repeat=3)), float)
    if kind == "sc":
        return g
    if kind == "fcc":  # nearest neighbours at distance 1
        base = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
        return (g[:, None] + base[None]).reshape(-1, 3) * np.sqrt(2)
    if kind == "chain":
        return np.c_[np.arange(n), np.zeros((n, 2))].astype(float)
    raise ValueError(kind)


def pull(pos, mass=None):
    """k for point masses: sqrt(m_i m_j) (3 rr - 1)/r^3, zero on the diagonal."""
    n = len(pos)
    mass = np.ones(n) if mass is None else np.asarray(mass, float)
    d = pos[:, None] - pos[None]
    r = np.linalg.norm(d, axis=2)
    np.fill_diagonal(r, 1.0)
    u = d / r[..., None]
    t = (3 * u[..., :, None] * u[..., None, :] - EYE) / r[..., None, None] ** 3
    t *= np.sqrt(mass[:, None] * mass[None])[..., None, None]
    t[np.arange(n), np.arange(n)] = 0
    return t.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)


def lower(k, side):
    """Least heat allowed by one cut. side: True for regions in A."""
    s = np.repeat(np.asarray(side, bool), 3)
    return np.linalg.svd(k[np.ix_(s, ~s)], compute_uv=False).sum()


def upper(k):
    n = len(k) // 3
    k2 = k @ k
    return 0.5 * sum(np.sqrt(np.clip(np.linalg.eigvalsh(k2[3*i:3*i+3, 3*i:3*i+3]), 0, None)).sum() for i in range(n))


def matching(pos, mass=None):
    """The simplest bound: pair up neighbours, each pair pays 4 sqrt(m m')/r^3 (PROOF.md, Corollary)."""
    n = len(pos)
    mass = np.ones(n) if mass is None else mass
    left, tot = set(range(n)), 0.0
    while len(left) > 1:
        i = min(left); left.discard(i)
        j = min(left, key=lambda q: np.linalg.norm(pos[i] - pos[q])); left.discard(j)
        tot += 4 * np.sqrt(mass[i] * mass[j]) / np.linalg.norm(pos[i] - pos[j]) ** 3
    return tot


def without_long_waves(k, side, pos, frac):
    """Lower bound when noise in the smoothest `frac` of all patterns is free and isn't counted as heat."""
    n = len(pos)
    r = np.linalg.norm(pos[:, None] - pos[None], axis=2)
    adj = (r < 1.01) & (r > 0)
    lap = np.diag(adj.sum(1)) - adj
    _, v = np.linalg.eigh(lap.astype(float))
    keep = np.kron(v[:, int(round(frac * n)):], EYE)
    s = np.repeat(np.asarray(side, bool), 3)
    w = np.where(s[:, None] & ~s[None], k, 0) - np.where(~s[:, None] & s[None], k, 0)
    return 0.5 * np.abs(np.linalg.eigvalsh(1j * keep.T @ w @ keep)).sum()


def checker(pos, scale=1.0):
    return np.rint(pos.sum(1) / scale).astype(int) % 2 == 0


def best_cut(k, n, tries=6, seed=0):
    """Local search over cuts, starting at random."""
    rng = np.random.default_rng(seed)
    best = 0
    for _ in range(tries):
        s = rng.random(n) < .5
        v = lower(k, s)
        while True:
            c = []
            for i in range(n):
                t = s.copy(); t[i] ^= True
                c.append(lower(k, t) if 0 < t.sum() < n else 0)
            i = int(np.argmax(c))
            if c[i] <= v + 1e-12:
                break
            s[i] ^= True; v = c[i]
        best = max(best, v)
    return best


if __name__ == "__main__":
    print("Heat per kilogram in units of G hbar/a^3 (a = distance to the nearest neighbour)")
    print("shape        N   one-line pairing   best simple cut   local-measurement model")
    for kind, sizes in (("chain", (2, 4, 8, 16, 64)), ("sc", (2, 3, 4, 5, 6, 8)), ("fcc", (2, 3, 4, 5))):
        for m in sizes:
            p = positions(kind, m); n = len(p); k = pull(p)
            if kind == "fcc":
                side = np.rint(p[:, 0] * np.sqrt(2)).astype(int) % 2 == 0
            else:
                side = checker(p)
            print(f"{kind:6s} {n:7d} {matching(p)/n:15.3f} {lower(k, side)/n:17.3f} {upper(k)/n:20.3f}")
    p = positions("sc", 3); k = pull(p)
    print("best cut found by search, 27 regions:", round(best_cut(k, 27, 3) / 27, 3))

    print("\nOne cut down the middle of a cube (only the surface pays): heat per kg falls with size")
    for m in (2, 4, 6, 8):
        p = positions("sc", m); print("  ", m, round(lower(pull(p), p[:, 0] < m / 2) / len(p), 3))

    print("\nFree noise in the smoothest patterns, 6^3 cube, checkerboard cut")
    p = positions("sc", 6); k = pull(p)
    for f in (0, 1/216, .05, .1, .25, .5, .75):
        print(f"   {f:5.3f} of patterns free: {without_long_waves(k, checker(p), p, f)/216:.3f}")

    print("\nUnequal masses, alternate light (1) and heavy (R), heat per kg, 6^3")
    s = checker(p)
    for R in (1, 10, 100, 1000):
        ms = np.where(s, 1.0, R); kk = pull(p, ms)
        cuts = [s, np.rint(p[:, 0]).astype(int) % 2 == 0, np.rint(p[:, 0] + p[:, 1]).astype(int) % 2 == 0]
        print(f"   R={R:5d}: at least {max(lower(kk, c) for c in cuts)/ms.sum():.3f}, model {upper(kk)/ms.sum():.3f}")

    print("\nRandom positions (hard core 0.7) and random masses 1 to 100, 150 regions: least of 20 tries")
    rng = np.random.default_rng(1); out = []
    for _ in range(20):
        q = []
        while len(q) < 150:
            c = rng.random(3) * 150 ** (1/3)
            if all(np.linalg.norm(c - b) > .7 for b in q):
                q.append(c)
        q = np.array(q); ms = 10 ** (2 * rng.random(150)); kk = pull(q, ms)
        out.append(max(lower(kk, rng.random(150) < .5) for _ in range(5)) / ms.sum())
    print("   per kg, in G hbar x (number density):", round(min(out), 3), "to", round(max(out), 3))
