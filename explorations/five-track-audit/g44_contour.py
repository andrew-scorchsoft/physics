"""Direct K1 Gauss integration in proper time, independent of K2 jump summation."""

import numpy as np
import math
from scipy.special import kv, roots_legendre
from fractions import Fraction as R
from math import factorial as fac

c = np.pi / 24
coeffs = []
for free in [("47.01", "-16.704"), ("13.553", "-7.028", "15.844", "-10.331")]:
    a = [R(1), R(), R(), R(), *map(R, free)]

    def poly(t):
        vals = [(R(1), R())]
        for j in range(1, len(a)):
            u, d = vals[-1]
            vals.append((u * (t + j - 1) / j, (d * (t + j - 1) + u) / j))
        return vals

    def pair(t):
        return [sum(b * z for b, z in zip(a, w)) for w in zip(*poly(t))]

    ts = [R(1, 2), R(1), R(3, 2)]
    A = [[w[0] for w in poly(t)[1:4]] + [-pair(t)[0]] for t in ts]
    for j in range(3):
        A[j] = [x / A[j][j] for x in A[j]]
        for k in range(3):
            if k != j:
                A[k] = [x - A[k][j] * z for x, z in zip(A[k], A[j])]
    a[1:4] = [r[-1] for r in A]
    B = 3 * pair(R(1))[1]
    a0 = list(map(float, a))
    a = [x / B for x in a]
    print(
        "rule",
        a0,
        "B",
        B,
        "P/Pprime",
        list(map(pair, ts)),
        "kappa/sqrt6",
        -3 * pair(ts[2])[1] / 8,
    )
    coeffs.append([float(v / fac(i)) for i, v in enumerate(a)])


def primitive(v):
    return np.array(
        [
            2 * np.sqrt(v),
            v,
            v * (np.log(np.where(v == 0, 1, v)) - 1),
            2 * v * np.sqrt(v) / 3,
        ]
    )


blocks = np.array([[0, 0.05], [0.2, 0.5], [1, 2], [5, 8]])
A = primitive(blocks[:, 1]) - primitive(blocks[:, 0])
print("condition", np.linalg.cond(A))
rows = []
for b in coeffs:
    for den in (100, 200):
        v = np.arange(60 * den + 1) / den
        mid = (v[1:] + v[:-1]) / 2
        f = np.exp(-mid) * np.polynomial.polynomial.polyval(mid, b)
        M = np.diff(primitive(v), axis=1)

        def defect(y):
            return np.array([math.fsum(w * y) for w in M]) - [0, 0, 1 / 3, 0]

        delta = np.linalg.solve(A, -defect(f))
        g = f.copy()
        for (l, r), d in zip(blocks, delta):
            g[round(l * den) : round(r * den)] += d
        print(
            len(b),
            1 / den,
            "raw",
            defect(f),
            "delta",
            delta,
            "resid",
            max(abs(defect(g))),
            "L1",
            np.sum(abs(g - f)) / den,
        )
        rows.extend([np.repeat(k, 200 // den) for k in [f, g]])
roots = [0.342854607053 + 0.387406260006j, 0.307839091110 + 0.344833450161j]


def contour(n):
    t = np.exp(np.linspace(np.log(0.08), np.log(32), n))
    a = np.exp(1j * np.linspace(-np.pi / 2, np.pi / 2, n // 2))
    return np.r_[-1j * t[::-1], 0.08 * a, 1j * t, 32 * a[::-1]]


def rule(n):
    s = (np.arange(12001) / (200 * c)) ** 0.25

    def panel(i, j, k):
        x, w = roots_legendre(k)
        l = s[i:j, None]
        d = np.diff(s)[i:j, None] / 2
        t = (l + d * (x + 1)).ravel()
        return t, (d * w).ravel(), np.repeat(np.arange(i, j), k)

    t, w, idx = [
        np.concatenate(z)
        for z in zip(panel(0, 1, 72), panel(1, 48, 22), panel(48, 12000, n))
    ]
    W = np.ascontiguousarray(
        (np.array(rows)[:, idx] * w * t**2 * 4 * np.pi).T, dtype=complex
    )

    def val(q):
        sgn = q.imag < 0
        u, k = np.unique(np.where(sgn, q.conjugate(), q), return_inverse=True)
        y = np.vstack(
            [
                1 - kv(1, z[:, None] * t) @ W / z[:, None]
                for z in np.array_split(u, max(1, len(u) // 8))
            ]
        )[k]
        return np.where(sgn[:, None], y.conjugate(), y)

    return val


C = [contour(n) for n in [200, 400, 800]]
q = np.concatenate([roots, *C])
V = rule(4)(q)
print("D roots absolute", abs(V[:2]))
for n, v in zip([200, 400, 800], np.split(V[2:], [600, 1800])):
    steps = np.angle(np.roll(v, -1, axis=0) / v)
    print(
        n,
        "wind",
        np.sum(steps, axis=0) / (2 * np.pi),
        "min",
        abs(v).min(0),
        "jump",
        abs(steps).max(0),
    )
    assert max(abs(steps.sum(0) / 2 / np.pi - [-2, 0] * 4)) < 1e-10
sub = np.arange(0, len(q), 13)
diff = np.max(abs(rule(8)(q[sub]) - V[sub]), axis=0)
print("max absolute change on subset", diff)
assert max(diff) < 1e-9
