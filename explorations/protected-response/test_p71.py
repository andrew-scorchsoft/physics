"""P71 independent test by OpenAI Codex, 30 December 2026. See FREEZE.md."""
import random
from itertools import product

import numpy as np

P = 1_000_003
# Digits 0,1,2,3 encode I,X,Y,Z respectively. XOR multiplies words up to phase.
SITE = (1, 2, 3)


def design(n, both):
    def word(*values, site):
        digits = [0] * n
        digits[site:site + len(values)] = values
        return sum(v * 4**(n - 1 - j) for j, v in enumerate(digits))

    fields = [word(a, site=j) for j in range(n) for a in SITE]
    edges = range(n - 1)
    axes = (1, 3) if both else (3,)
    controls = fields + [word(a, a, site=j) for j in edges for a in axes]
    graph = [0] + fields + [word(a, b, site=j) for j in edges
                           for a, b in product(SITE, repeat=2)]
    rng = random.Random(28071 + n)
    settings = [[rng.randint(-7, 7) for _ in controls] for _ in range(64)]
    return np.array(controls), np.array(graph), np.array(settings, dtype=np.int64)


def basis(n):
    """Real and imaginary parts in separate signed integer arrays."""
    unit = np.eye(2, dtype=np.int64)
    real = np.array([unit, [[0, 1], [1, 0]], 0 * unit, [[1, 0], [0, -1]]])
    imag = np.zeros_like(real)
    imag[2] = [[0, -1], [1, 0]]
    x, y = real, imag
    for _ in range(1, n):
        x, y = (np.kron(x, real) - np.kron(y, imag),
                np.kron(x, imag) + np.kron(y, real))
    return x, y


def moments(n, controls, h):
    """Return tr(H^r b) for all b, sorted by setting then power."""
    d = 2**n
    x, y = (u.reshape(d*d, d*d) for u in basis(n))
    a = (h @ x[controls]).reshape(-1, d, d)
    b = (h @ y[controls]).reshape(-1, d, d)
    # H and b are Hermitian, so trace uses the real Frobenius inner product.
    u = np.broadcast_to(np.eye(d, dtype=np.int64), a.shape)
    v = np.zeros_like(u)
    rows = []
    for r in range(d):
        left, right = u.reshape(len(h), -1), v.reshape(len(h), -1)
        rows.append((left @ x.T + right @ y.T) % P)
        if r + 1 < d:
            u, v = (u @ a - v @ b) % P, (u @ b + v @ a) % P
    return np.stack(rows, axis=1).reshape(-1, d*d)


def rank_mod(matrix):
    """Row elimination modulo P. Normalise before multiplying by pivot factors."""
    m = matrix % P
    rank = 0
    for j in range(m.shape[1]):
        pivot = np.flatnonzero(m[rank:, j])
        if not pivot.size:
            continue
        k = rank + pivot[0]
        m[[rank, k]] = m[[k, rank]]
        row = (m[rank, j:] * pow(int(m[rank, j]), -1, P)) % P
        tail = m[rank + 1:, j:]
        tail[:] = (tail - tail[:, :1] * row) % P
        rank += 1
    return rank


def run(n, both):
    # Even a difference of two d-term products of residues fits in int64.
    d = 2**n
    assert 2 * d * P**2 < np.iinfo(np.int64).max
    controls, graph, settings = design(n, both)
    t = moments(n, controls, settings)
    h = np.repeat(settings, d, axis=0)
    allowed = np.zeros(d*d, dtype=bool)
    allowed[graph] = True
    ranks = np.zeros(2, dtype=np.int64)
    # The Pauli sign transform on the conjugate rows is invertible mod P.
    # For character c it keeps just the columns (a,b) with a XOR b = c.
    for c in range(d*d):
        outputs = c ^ controls
        block = h * t[:, outputs]
        ranks += (rank_mod(block), rank_mod(block[:, allowed[outputs]]))
    columns = len(controls) * np.array([d*d, len(graph)])
    full, local = columns - ranks

    # i[Z1 Z2, h1] = 2 h_Y X1 Z2 - 2 h_X Y1 Z2. Both terms have
    # character Z1 Z2, so conjugation preserves whether their sum vanishes.
    xz = controls[0] ^ controls[5]
    yz = controls[1] ^ controls[5]
    w = (2 * (h[:, 1] * t[:, xz] - h[:, 0] * t[:, yz])) % P
    hits = np.flatnonzero(w)
    first = None
    if hits.size:
        i = int(hits[0])
        first = (1 + i // d, i % d, int(w[i]))
    if both:
        ok = full == d*d - 1 and local == (15 if n == 2 else 3*n) and hits.size > 0
    else:
        ok = full >= d*d - 1 + n - 1 and local > 3*n and hits.size == 0
    print(n, 'XX+ZZ' if both else 'ZZ', *columns, *ranks, full, local,
          len(hits), first, 'PASS' if ok else 'FAIL')
    return ok


def main():
    print('n axes columns(full graph) ranks(full graph) nullities(full graph) '
          'nonzero_base_moments first(setting,r,residue) verdict')
    results = [run(n, both) for n in (2, 3, 4) for both in (True, False)]
    if not all(results):
        raise SystemExit('P71 failed')


if __name__ == '__main__':
    main()
