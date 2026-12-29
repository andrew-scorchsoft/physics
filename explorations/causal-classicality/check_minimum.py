#!/usr/bin/env python3
"""OpenAI Codex independent P41 tester, MINIMUM.md at 2398c380.

Requires NumPy, SciPy and SymPy. Run single threaded with OPENBLAS_NUM_THREADS=1.
Use --save NAME to preserve the best endpoint, or --certify NAME to check its scores.
"""
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import scipy
from scipy.optimize import minimize

NEXT = [1, 2, 3, 4, 0]
PREV = [4, 0, 1, 2, 3]
L = (2 + 2*np.sqrt(2)*np.cos(np.pi/5))/5


def bound(t, w):
    z = np.exp(2j*np.pi/5)
    return (abs(2-t+(1+t-w)*z) + abs(2+w*z))/5


U = max(bound(0, 21/125), bound(168/775, 0))
SETTINGS = dict(maxiter=500, ftol=1e-14, gtol=1e-10, maxls=50)


def adj(a):
    return a.swapaxes(-2, -1).conj()


def pack(z):
    return np.concatenate((z.real.ravel(), z.imag.ravel()))


def evaluate(x, r, beta, endpoint=False):
    real, imag = x.reshape(2, 2*r, 5)
    u, s, vh = np.linalg.svd(real + 1j*imag, full_matrices=False)
    if min(s) <= 0:
        raise ArithmeticError("Rank deficient polar argument")
    q = u @ vh
    a = q.T.reshape(5, 2, r)
    left, values, right_h = np.linalg.svd(a @ adj(a[NEXT]))
    edges = values.sum(axis=1)
    if endpoint:
        return q, edges
    # Minimise the negative smooth minimum. Shift by the minimum for stability.
    low = min(edges)
    p = np.exp(-beta*(edges-low))
    value = np.log(p.sum())/beta - low
    # With real Frobenius pairing, d||B||_* has gradient polar(B).
    reader = -(p/p.sum())[:, None, None] * (left @ right_h)
    grad_a = reader @ a[NEXT] + adj(reader[PREV]) @ a[PREV]
    # Adjoint derivative of the thin polar map at u diag(s) vh.
    # Rotate into singular coordinates. Normal and tangential terms
    # respectively divide by a singular value and a pairwise sum.
    gv = grad_a.reshape(5, 2*r).T @ adj(vh)
    h = adj(u) @ gv
    grad = ((gv-u@h)/s + u@((h-adj(h))/(s+s[:, None]))) @ vh
    return value, pack(grad)


def check(q, edges, worst, seed, beta):
    def record(label, residual):
        err = float(abs(residual))
        if not np.isfinite(err) or err > 1e-9:
            raise ArithmeticError(f"{seed=} {beta=} {label} {err=}")
        worst[label] = max(worst.get(label, 0.), err)

    record("isometry Frobenius", np.linalg.norm(adj(q) @ q - np.eye(5)))
    record("upper bound excess", max(edges.mean()-U, 0.))
    r = len(q)//2
    # Independently assemble each edge from scalar products of the rows.
    for i, j in enumerate(NEXT):
        a, b, c, d = [sum(q[f*r+k, i]*q[g*r+k, j].conj() for k in range(r))
                      for f in range(2) for g in range(2)]
        score = np.sqrt(sum(abs(x)**2 for x in (a,b,c,d)) + 2*abs(a*d-b*c))
        record("determinant discrepancy", score-edges[i])


def search():
    worst = {}
    results = []
    print(f"NumPy {np.__version__}, SciPy {scipy.__version__}, L={L:.17g} U={U:.17g}")
    print("| r | Seed | b | Iter | Status | 01 | 12 | 23 | 34 | 40 | Min |")
    print("|" + " ---: |"*11)
    for r, start in [(3, 23101), (4, 23201)]:
        for seed in range(start, start+8):
            rng = np.random.Generator(np.random.PCG64(seed))
            shape = (2*r, 5)
            x = pack(rng.standard_normal(shape) + 1j*rng.standard_normal(shape))
            for beta in [25, 250, 2500, 25000]:
                out = minimize(evaluate, x, args=(r, beta), jac=True,
                               method="L-BFGS-B", options=SETTINGS)
                x = out.x
                q, edges = evaluate(x, r, beta, endpoint=True)
                check(q, edges, worst, seed, beta)
                results.append((min(edges), seed, beta, q, edges, out))
                print(f"| {r} | {seed} | {beta} | {out.nit} | {out.status} | "
                      + " | ".join(f"{e:.16f}" for e in (*edges, min(edges))) + " |")
    for name, err in worst.items():
        print(name, f"{err:.6g}")
    print("Nonconvergence", sum(not t[-1].success for t in results), "/", len(results))
    for _, seed, beta, _, _, out in results:
        if not out.success:
            print(seed, beta, out.message)
    low, seed, beta, q, edges, _ = max(results, key=lambda item: item[0])
    print(f"Best {seed=} {beta=} minimum {low:.17g} gain {low-L:.17g}")
    print("PASS" if low >= L+1e-5 else "FAIL", "P41 numerical prediction")
    return q, edges


def certify(filename, reference=None):
    """Adapted from check_five.py. Enclose all orthonormalised edge scores on a decimal grid."""
    from fractions import Fraction
    from sympy import QQ, QQ_I

    def dot(a, b):
        return sum(QQ_I(u.x, -u.y) * t for u, t in zip(a, b))

    def mod2(z):
        return z.x**2 + z.y**2

    with open(filename, encoding="utf-8") as src:
        rows = [[QQ(Fraction(s)) for s in line.split()]
                for line in src if not line.startswith("#")]
    if len(rows) not in (6, 8) or any(len(row) != 10 for row in rows):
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
    # L = (2 + sqrt(3 + sqrt(5)))/5. After subtracting 1e-5
    # from the weakest guaranteed score, test L by two safe squarings.
    t = 5*(QQ(min(lower), scale)-QQ(1, 10**5))-2
    if t <= 0 or t*t <= 3 or (t*t-3)**2 <= 5:
        raise ArithmeticError("The exact witness does not clear the target")
    if reference is not None:
        if max(abs(np.asarray(lower)/scale-reference)) > 1e-9:
            raise ArithmeticError("Certificate disagrees with endpoint scores")
    print("Exact fixed channel clears L+1e-5 on each of the five edges")


def main():
    cli = ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--save", type=Path)
    mode.add_argument("--certify", type=Path)
    args = cli.parse_args()
    if args.certify:
        certify(args.certify)
        return
    q, edges = search()
    with TemporaryDirectory() as d:
        filename = args.save or (Path(d)/"min-witness.txt")
        with filename.open("x", encoding="utf-8") as dst:
            np.savetxt(dst, np.column_stack((q.real, q.imag)), fmt="%.17g",
                       header="five real columns followed by five imaginary columns")
        certify(filename, edges)


if __name__ == "__main__":
    main()
