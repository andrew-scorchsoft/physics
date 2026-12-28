"""Run with Python 3 and NumPy. No external data. These test the proof, not nature."""
from itertools import combinations, product
import numpy as np


def rect(rows, cols):
    return set(product(combinations(sorted(rows), 2), combinations(sorted(cols), 2)))


def plan(m, n, reports):
    inside = list(product(range(1, m), range(1, n)))
    a, b = min(inside, key=lambda ij: abs(reports[ij]))
    settings = set()
    for i, j in inside:
        settings.update(rect({0, i, a}, {0, j, b}))
    assert len(settings) <= 6 * len(inside)
    return sorted(settings)


def read_angles(table, r):
    (i, k), (j, l) = r
    x = table[i, j] - table[k, j] - table[i, l] + table[k, l]
    return (1, 0, -1, 0)[x % 4]


def exact(m, n):
    table = np.zeros((m, n), dtype=int)
    classes = {}
    for z in product(range(4), repeat=(m-1)*(n-1)):
        table[1:, 1:] = np.reshape(z, (m-1, n-1))
        settings = plan(m, n, np.array([1, 0, -1, 0])[table])
        key = tuple((r, read_angles(table, r)) for r in settings)
        representative = min(z, tuple(-x % 4 for x in z))
        assert classes.setdefault(key, representative) == representative
    for r in rect(range(m), range(n)):
        (i, k), (j, l) = r
        table.fill(0)
        table[i, j] = table[k, l] = 1
        alt = table.copy()
        alt[k, l] = 3
        assert {q for q in rect(range(m), range(n))
                if read_angles(table, q) != read_angles(alt, q)} == {r}
    print(m, n, len(classes), 'exact conjugation classes')


def svd_checks():
    rng = np.random.default_rng(139)
    for m, n in [(2, 2), (3, 7), (8, 5)]:
        for h in [1, 1e-3, 1e-6]:
            for _ in range(24):
                a = np.zeros((m, n))
                a[1:, 1:] = rng.uniform(-np.pi, np.pi, (m-1, n-1))*h
                b = a.copy()
                b[1:, 1:] *= rng.choice([-1, 1], size=(m-1, n-1))
                A, B = np.exp(1j*a), np.exp(1j*b)
                eps = h*h/3
                reports = A.real + rng.uniform(-eps, eps, (m, n))
                for r in plan(m, n, reports):
                    sub = np.ix_(*r)
                    def cos_from_svd(M):
                        sv = np.linalg.svd(M[sub]/2, compute_uv=False)
                        return 1 - 8*np.prod(sv)**2
                    x, y = cos_from_svd(A), cos_from_svd(B)
                    assert abs(x-np.cos(a[sub][0,0]+a[sub][1,1]
                                        -a[sub][0,1]-a[sub][1,0])) < 1e-13
                    # Remaining reports can be the midpoints of x and y.
                    eps = max(eps, abs(x-y)/2)
                assert min(np.max(abs(A-B)), np.max(abs(A-B.conj()))) <= 15*np.sqrt(eps)
                w = np.outer(*(rng.normal(size=k)+1j*rng.normal(size=k) for k in (m, n)))
                w /= np.linalg.norm(w)
                np.testing.assert_allclose(np.linalg.svd(A*w, compute_uv=False),
                                           np.linalg.svd(A.conj()*w, compute_uv=False), atol=1e-13)
    print('216 SVD and stability checks passed')


if __name__ == '__main__':
    exact(3, 3)
    exact(3, 4)
    svd_checks()
