from amplitudes import *
import rank as r, flint as fl

# Exact polynomial matrix for the supplied sign
V = [dot(int(u) - 1, 9 + int(v)) * (-1 if v == "4" else 1) for u, v in r.A] + [
    dot(int(u) - 1, int(v) - 1) for u, v in r.B
]
D0 = [prod(V[k] for k in mon) for mon in r.S]
D = [reduce(sum(D0[k] * v for k, v in coeff.items())) for mon, coeff in r.basis]
assert all(m[2] == m[3] == sum(m[4:8]) % 2 for f in D for m, v in f.terms())
print("built", len(D), sum(map(len, D)))
import numpy as np

tabs = defaultdict(lambda: np.zeros((625, 201), dtype=np.int64))
for j, f in enumerate(D):
    for m, v in f.terms():
        h, g, _, _, i, k, l, w, *_ = map(int, m)
        tabs[h, g][125 * i + 25 * k + 5 * l + w, j] = int(v)


def ev(a, b0):
    return sum(t * (a**i * b0**j % P) for (i, j), t in tabs.items()) % P


P = 1000003


def kernel(a, b0):
    M = fl.nmod_mat(ev(a, b0).tolist(), P)
    T, n = M.rref()
    piv = [next(j for j in range(201) if T[i, j]) for i in range(n)]
    free = sorted(set(range(201)) - set(piv))
    assert free == [35, 110, 172, 200], free
    L = [[0] * 201 for k in free]
    for u, k in enumerate(free):
        L[u][k] = 1
        for i, j in enumerate(piv):
            L[u][j] = int(-T[i, k])
    return L


def verify():
    points = [(10 + i, 1 + j) for i in range(8) for j in range(8 - i)]
    N = []
    for a, b0 in points:
        T = kernel(a, b0)
        N.append([int(v) * 8 * (1 + a) ** 2 % P for v in sum(T, [])])
    mons = [(i, j) for i in range(8) for j in range(8 - i)]
    G = fl.nmod_mat([[a**i * b0**j % P for i, j in mons] for a, b0 in points], P)
    sol = G.inv() * fl.nmod_mat(N, P)
    for u in range(4):
        vec = [
            sum(
                ((int(sol[h, u * 201 + k]) + P // 2) % P - P // 2) * x**i * b**j
                for h, (i, j) in enumerate(mons)
            )
            for k in range(201)
        ]
        res = sum(f * v for f, v in zip(D, vec))
        print(
            "null vector",
            u,
            "pivot",
            str(vec[[35, 110, 172, 200][u]]),
            "residual terms",
            len(res),
            "nonzero entries",
            sum(bool(v) for v in vec),
        )
        assert not res
        for j, k in enumerate([35, 110, 172, 200]):
            assert vec[k] == (8 * (x + 1) ** 2 if j == u else 0)


verify()
