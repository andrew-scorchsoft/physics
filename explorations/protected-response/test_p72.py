"""P72 independent test, OpenAI Codex, 30 December 2026. See LOAD-FREEZE.md."""

import random

import numpy as np

G1, G2 = 1 / 32, 1 / 8
STEP = 1e-4
SINGLE = np.array([[[1, 0], [0, 1]], [[0, 1], [1, 0]],
                   [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def design(n):
    # Two bits per site in I,X,Y,Z order. Pauli multiplication modulo phase is XOR.
    words = np.ones((1, 1, 1))
    for _ in range(n):
        words = np.kron(words, SINGLE)
    sites = [4**j for j in reversed(range(n))]
    inputs = [0] + [p * i for i in sites for p in (1, 2, 3)]
    inputs += [p * (i + j) for i, j in zip(sites, sites[1:]) for p in (1, 3)]
    rng = random.Random(28072 + n)
    x = np.array([[1.] + [rng.uniform(-1, 1) for _ in inputs[1:]] for _ in range(96)])
    core = 20 * words[0] + np.einsum("ra,aij->rij", x[:, 1:], words[inputs[1:]])
    levels, vecs = np.linalg.eigh(core)
    v = vecs[:, :, 0]
    means = np.einsum("ri,wij,rj->rw", v.conj(), words, v).real
    return np.array(inputs), x, levels[:, 0], levels[:, 1] - levels[:, 0], means


def relaxed(c, g, b, eps):
    # D1 = -G1 X, D2 = I. Interpolate the full scalar quadratic in u.
    def energy(u):
        t = 1 - u / 2
        return c * t**2 + eps * (-G1 * c * u * t + u**2 / 2) + (u - b)**2 / (2 * g)

    left, mid, right = energy(-1), energy(0), energy(1)
    curvature = left + right - 2 * mid
    if curvature <= 0:
        return np.nan, curvature
    return energy((left - right) / (2 * curvature)), curvature


def check_probe(n, c, rows, misses):
    for g, row in zip((G1, G2), rows):
        residuals, curvatures = [], []
        for eps in (-STEP, STEP):
            values = []
            for b in (-STEP, 0, STEP):
                e, k = relaxed(c, g, b, eps)
                values.append(e)
                curvatures.append(k)
            residuals.append((values[0] - values[2]) / (2 * STEP) - values[1])
        num = (residuals[1] - residuals[0]) / (2 * STEP)
        # Contract the measured identity-character row with the probe.
        controls = row.size // 2 - 1
        pred = row @ np.r_[-20 * G1, np.full(controls, -G1), 1., np.zeros(controls)]
        print(f"  g={g:g} min curvature={min(curvatures):.9g} row={pred:.11g} "
              f"difference estimate={num:.11g} error={abs(num - pred):.3g}")
        if not min(curvatures) > 0:
            misses.append(f"n={n} g={g} curvature={min(curvatures)}")
        if not abs(num - pred) < 2e-5:
            misses.append(f"n={n} g={g} derivative error={abs(num - pred)}")
        if not (abs(num) < 2e-5 if g == G1 else abs(num) > 0.1):
            misses.append(f"n={n} g={g} probe derivative={num}")


def run(n, misses):
    inputs, x, c, gaps, means = design(n)
    print(f"n={n} min gap={min(gaps):.10g} first c={c[0]:.11g}")
    for r in np.flatnonzero(~(gaps > 1e-6)):
        misses.append(f"n={n} base={r + 1} gap={gaps[r]}")
    # Each sign orbit contributes one base row per character by orthogonality.
    totals = [0, 0]
    weakest = [1., 1.]
    largest_tail = [0., 0.]
    for char in range(4**n):
        projected = x * means[:, inputs ^ char]

        def block(g):
            gc = g * c[:, None]
            return -np.hstack((projected, gc * projected)) / (1 + gc / 2)

        first, second = block(G1), block(G2)
        if char == 0:
            check_probe(n, c[0], (first[0], second[0]), misses)
        for j, matrix in enumerate((first, np.vstack((first, second)))):
            singular = np.linalg.svd(matrix, compute_uv=False)
            ratios = singular / singular[0]
            rank = np.count_nonzero(ratios > 1e-9)
            nullity = matrix.shape[1] - rank
            low = min(ratios[:rank], default=0.)
            high = max(ratios[rank:], default=0.)
            totals[j] += rank
            weakest[j] = min(weakest[j], low)
            largest_tail[j] = max(largest_tail[j], high)
            expected = (1 if char == 0 else 3) - j
            if not (nullity == expected and low > 1e-8 and high < 1e-11):
                word = "".join("IXYZ"[(char >> (2*i)) & 3] for i in reversed(range(n)))
                misses.append(f"n={n} {word} loads={j+1} nullity={nullity} "
                              f"expected={expected} kept min={low} discarded max={high}")
    for j in range(2):
        print(f"  loads={j+1} rank={totals[j]} nullity={2*len(inputs)*4**n - totals[j]} "
              f"kept min={weakest[j]:.7g} discarded max={largest_tail[j]:.7g}")


if __name__ == "__main__":
    misses = []
    for n in (2, 3, 4):
        run(n, misses)
    for miss in misses:
        print("MISS", miss)
    print("P72 FAIL" if misses else "P72 PASS", len(misses), "misses")
    raise SystemExit(bool(misses))
