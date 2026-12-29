#!/usr/bin/env python3
"""Independent test of P40, following CHALLENGE.md at 02e38479. OpenAI Codex.

Run with NumPy, mpmath and SymPy. Use --save NAME to keep a fresh witness
or --certify NAME to check the archived witness without rerunning the search.
A refuted prediction is a valid result. Numerical failures exit nonzero.
"""
from argparse import ArgumentParser
from math import cos, pi, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


def bound(t, w):
    z = np.exp(2j * pi / 5)
    return (abs(2 - t + (1 + t - w) * z) + abs(2 + w * z)) / 5


L = (2 + 2 * sqrt(2) * cos(pi / 5)) / 5
U = max(bound(0, 21/125), bound(168/775, 0))
TOL = 1e-9
THRESHOLD = 1e-7
STEPS = 800
NEXT = [1, 2, 3, 4, 0]
PREV = [4, 0, 1, 2, 3]


def adj(a):
    return a.conj().swapaxes(-2, -1)


def project(a):
    left, _, right_h = np.linalg.svd(a, full_matrices=False)
    return left @ right_h


def solve(r, seed, worst):
    def check(label, residual):
        error = float(np.max(np.abs(residual)))
        if not np.isfinite(error) or error > TOL:
            raise ArithmeticError(f"{r=} {seed=} {step=} {label} {error=}")
        worst[label] = max(worst.get(label, 0), error)

    rng = np.random.Generator(np.random.PCG64(seed))
    shape = (2*r, 5)
    v = project(rng.standard_normal(shape) + 1j * rng.standard_normal(shape))
    previous = 0.
    for step in range(STEPS + 1):
        check("isometry (Frobenius)", np.linalg.norm(adj(v) @ v - np.eye(5)))
        x = v.T.reshape(5, 2, r)
        b = x @ adj(x[NEXT])
        left, sigma, right_h = np.linalg.svd(b)
        edges = sigma.sum(axis=1)
        mean = float(edges.mean())
        check("mean drop", max(previous - mean, 0))
        check("excess over U", max(mean - U, 0))
        previous = mean
        # Maximise Re Tr(W_i B_i). (S X)_{i+1} = W_i X_i.
        reader = adj(left @ right_h)
        check("unitarity", reader @ adj(reader) - np.eye(2))
        readout = reader @ x
        aligned = np.sum(x[NEXT].conj() * readout, axis=(1, 2))
        check("aligned edge", aligned - edges)
        if step == STEPS:
            break
        y = x + (readout[PREV] + adj(reader) @ x[NEXT]) / 2
        v = project(y.reshape(5, 2*r).T)

    # Rebuild all five 2x2 products by scalar inner products. Use the
    # determinant identity independently of the optimisation SVD.
    for i, j in enumerate(NEXT):
        a, c, d, e = (np.vdot(v[k*r:(k+1)*r, j], v[h*r:(h+1)*r, i])
                      for h in range(2) for k in range(2))
        rescore = sqrt(sum(abs(u)**2 for u in (a, c, d, e)) + 2*abs(a*e - c*d))
        check("determinant edge", rescore - edges[i])
    return mean, float(edges.min()), v, edges


def verify(filename):
    import mpmath as mp
    with mp.workdps(90):
        with open(filename, encoding="utf-8") as src:
            rows = [line.split() for line in src if not line.startswith("#")]
        x = mp.matrix([[mp.mpc(row[k], row[k+5]) for k in range(5)] for row in rows])
        q, _ = mp.qr(x)
        q = q[:, :5]
        err = mp.norm(q.H * q - mp.eye(5))
        if err > mp.mpf("1e-80"):
            raise ArithmeticError(f"High precision QR failed {err=}")
        r = q.rows // 2
        blocks = [mp.matrix([[q[h*r+k, i] for k in range(r)] for h in range(2)])
                  for i in range(5)]
        edges = []
        for i, j in enumerate(NEXT):
            b = blocks[i] * blocks[j].H
            edges.append(mp.sqrt(mp.norm(b)**2 + 2*abs(mp.det(b))))
        target = (2 + 2 * mp.sqrt(2) * mp.cos(mp.pi / 5)) / 5
        gain = mp.fsum(edges) / 5 - target
        print("High precision mean gain", mp.nstr(gain, 32),
              "minimum gain", mp.nstr(min(edges) - target, 32))
        if gain <= mp.mpf("1e-7"):
            raise ArithmeticError("High precision check did not confirm the excess")


def certify(filename):
    """Enclose all independently orthonormalised edge scores on a decimal grid."""
    from fractions import Fraction
    from sympy import QQ, QQ_I

    def dot(a, b):
        return sum(QQ_I(u.x, -u.y) * t for u, t in zip(a, b))

    def mod2(z):
        return z.x**2 + z.y**2

    with open(filename, encoding="utf-8") as src:
        rows = [[QQ(Fraction(s)) for s in line.split()]
                for line in src if not line.startswith("#")]
    if len(rows) not in (6, 10) or any(len(row) != 10 for row in rows):
        raise ValueError("Unexpected witness dimensions")
    r = len(rows) // 2
    columns, norms = [], []
    for i in range(5):
        col = [QQ_I(row[i], row[i+5]) for row in rows]
        for older, n in zip(columns, norms):
            weight = dot(older, col) / QQ_I(n)
            col = [u - weight*t for u, t in zip(col, older)]
        n = dot(col, col).x
        if n <= 0 or any(dot(old, col) for old in columns):
            raise ArithmeticError("Exact orthogonalisation failed")
        columns.append(col)
        norms.append(n)

    # Squared trace norm is (s + 2 sqrt(d)) / p. For each rational trial
    # score k/scale, compare without radicals, squaring only positive terms.
    scale = 10**16
    lower = []
    for i, j in enumerate(NEXT):
        b = [dot(columns[j][k*r:(k+1)*r], columns[i][h*r:(h+1)*r])
             for h in range(2) for k in range(2)]
        s = sum(map(mod2, b))
        d = mod2(b[0]*b[3] - b[1]*b[2])
        p = norms[i]*norms[j]
        lo, hi = 0, scale + 1
        while hi - lo > 1:
            k = (lo + hi) // 2
            delta = p * QQ(k, scale)**2 - s
            if delta < 0 or delta*delta < 4*d:
                lo = k
            else:
                hi = k
        lower.append(lo)
    print("Exact edge lower numerators", *lower, "over", scale)
    print("Exact mean >", sum(lower), "/", 5*scale)
    # L = (2 + sqrt(2)*(1+sqrt(5))/2)/5 < .858 by squaring:
    # (sqrt(2)*(1+sqrt(5))/2)^2 = 3 + sqrt(5) < 3 + 2.237 < 2.29^2.
    if min(lower) <= 0 or QQ(sum(lower), 5*scale) <= QQ(858, 1000) + QQ(1, 10**7):
        raise ArithmeticError("Exact threshold check failed")


def main():
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--certify", type=Path, help="check an existing witness only")
    mode.add_argument("--save", type=Path, help="keep the new witness in a fresh file")
    args = parser.parse_args()
    if args.certify:
        verify(args.certify)
        certify(args.certify)
        return
    worst, results = {}, []
    print(f"L={L:.17g} U={U:.17g}")
    print("| Waste | Seed | 01 | 12 | 23 | 34 | 40 | Mean | Minimum |")
    print("|" + " ---: |" * 9)
    for r, start in [(3, 22001), (5, 22101)]:
        for seed in range(start, start + 12):
            mean, low, v, edges = solve(r, seed, worst)
            results.append((mean, low, seed, v))
            print(f"| {r} | {seed} | " +
                  " | ".join(f"{y:.16f}" for y in (*edges, mean, low)) + " |")
    mean, _, seed, v = max(results, key=lambda x: x[0])
    _, low, min_seed, _ = max(results, key=lambda x: x[1])
    print(f"Best mean {mean:.17g} seed {seed}, gain {mean - L:.6g}")
    print(f"Best fixed minimum {low:.17g} seed {min_seed}, gain {low - L:.6g}")
    for name, err in worst.items():
        print(name, f"{err:.6g}")
    if mean > L + THRESHOLD:
        with TemporaryDirectory() as folder:
            filename = args.save or (Path(folder) / "five-witness.txt")
            # Text round-trip with enough digits to recover binary64 exactly.
            with filename.open("x", encoding="utf-8") as dst:
                np.savetxt(dst, np.column_stack((v.real, v.imag)), fmt="%.17g",
                           header="five real columns followed by five imaginary columns")
            verify(filename)
            certify(filename)
        print("FALSE P40, verified counterexample to the mean conjecture")
        return
    print("PASS P40, no counterexample in these runs")


if __name__ == "__main__":
    main()
