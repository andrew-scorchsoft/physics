#!/usr/bin/env python3
"""Independent numerical replication of P39, from FREEZE.md alone. OpenAI Codex.

Run with Python 3 and NumPy. Each printed success and visibility is the
minimum over paths and cyclic edges, respectively. All tests use absolute error.
"""
from itertools import product
from math import cos, pi, sin, sqrt, tan

import numpy as np

TOL = 1e-9
worst = {}
failures = []
case = ""


def check(label, residual):
    err = float(np.max(np.abs(residual)))
    if not np.isfinite(err) or err > TOL:
        failures.append(f"{case} {label} {err:.12g}")
    worst[label] = max(worst.get(label, 0.0), err)


def adjoint(a):
    return a.conj().swapaxes(-1, -2)


def positive(label, a):
    check(label + " Hermiticity", a - adjoint(a))
    check(label + " negative eigenvalue", np.minimum(0, np.linalg.eigvalsh(a)))


def signed_scores(effects):
    # The first index is public sign. Sum sealed outcomes before taking moduli.
    d = effects.shape[-1]
    rows = np.arange(d)
    return np.abs(effects.sum(axis=1)[:, (rows + 1) % d, rows]).sum(axis=0)


def spectral(d, t, alpha):
    c = np.cos((2 * pi * np.arange(d) + alpha) / d)
    x = c**2
    y = np.sqrt(x + t / 2 + np.sqrt(t**2 / 4 + 2 * t * x))
    b = np.mean(y / (y**2 - x))
    return c, y, b, np.mean(y + t * y / (y**2 - x))


def binary(d, t):
    global case
    case = f"binary {d=} {t=}"
    k = np.arange(d)
    f = np.exp(2j * pi * np.outer(k, k) / d) / sqrt(d)
    alpha = pi if d % 4 == 0 else 0
    c, y, b, target = spectral(d, t, alpha)
    grid = [spectral(d, t, 2 * pi * j / 31)[3] for j in range(31)]
    check("binary twist excess", np.maximum(0, np.array(grid) - target))

    effects = np.empty((2, d, d, d), complex)
    for sign, s in enumerate([1, -1]):
        r = (f / (y - s * c)) @ adjoint(f)
        base = (f * (y - s * c)) @ adjoint(f)
        for g in range(d):
            col = r[:, g]
            effects[sign, g] = t * np.outer(col, col.conj()) / 2
            dual = base.copy()
            dual[g, g] -= 1 / b
            positive("binary dual", dual)
    positive("binary effect", effects)
    check("binary completeness", effects.sum(axis=(0, 1)) - np.eye(d))
    p = effects[:, k, k, k].sum(axis=0)
    v = signed_scores(effects)
    check("binary success", p - t * b**2)
    check("binary visibility", v - (y.mean() - t * b))
    print(case, f"p={p.real.min():.10f} v={v.min():.10f} best_grid_minus_target={max(grid)-target:.4g}")


def ports(kraus, i, j, align, predicted):
    # Keep the path reference and digit, sum probabilities over all hidden
    # indices and messages. The splitter acts on the requested pair only.
    messages, q, d, _, _ = kraus.shape
    identity = np.eye(q)
    obs = np.zeros((messages, d*q, d*q), complex)
    left, right = slice(i*q, (i+1)*q), slice(j*q, (j+1)*q)
    obs[:, left, right] = align
    obs[:, right, left] = adjoint(align)
    support = np.zeros((d*q, d*q))
    support[left, left] = support[right, right] = identity
    check("ports observable square", obs @ obs - support)
    projectors = np.stack(((support + obs)/2, (support - obs)/2,
                           np.broadcast_to(np.eye(d*q) - support, obs.shape)))

    # Amplitudes include the original 1/sqrt(d), including paths scoring zero.
    amps = kraus.transpose(0, 4, 3, 1, 2).reshape(messages, d*q, q*d) / sqrt(d)
    rho = amps @ adjoint(amps)
    dephased = rho * np.kron(np.eye(d), np.ones((q, q)))
    for phase, sign in [(0, 1), (pi, -1)]:
        phases = np.ones(d, complex)
        phases[i] = np.exp(1j * phase)
        field = np.repeat(phases, q)
        coherent = field[:, None] * rho * field.conj()[None, :]

        # Independent check by summing squared splitter amplitudes.
        a = amps[:, left] * phases[i]
        b = align @ amps[:, right]
        splitter = np.array([np.sum(np.abs(a + s*b)**2)/2 for s in (1, -1)])
        for noise in (0, 1, 1/5):
            state = (1-noise) * coherent + noise * dephased
            prob = np.einsum("pmij,mji->p", projectors, state)
            check("ports normalisation", prob.sum() - 1)
            check("ports positivity", np.minimum(0, prob.real))
            check("ports imaginary part", prob.imag)
            check("ports zero score", prob[2] - (1 - 2/d))
            if noise == 0:
                check("ports splitter cross-check", prob[:2] - splitter)
            mean = prob[0] - prob[1]
            expected = sign * (1 - noise) * 2 * predicted / d
            check(f"ports mean at noise {noise}", mean - expected)
            # Fair assignment of zero scores is the two-outcome POVM (I ± O)/2.
            check("ports binary probabilities",
                  prob[:2] + prob[2]/2 - np.array([1 + expected, 1 - expected])/2)
            if phase == noise == 0:
                raw = prob.real
    return raw


def hybrid(d, m, q, z, balanced=False):
    global case
    case = f"hybrid {d=} M={m} {q=} {z=}"
    K = m*q*q
    paths = np.arange(d)
    intervals = np.array_split(np.arange(d//q), m*q)
    transform = np.exp(2j * pi * np.outer(paths, paths) / d)
    kraus = np.empty((m, q, d, q, d), complex)  # message, discard, guess, digit, path
    for index, band in enumerate(intervals):
        msg, a = divmod(index, q)
        x = np.full(d, z / (m*q))
        x[band] += q * (1-z)
        coeff = (transform.conj().T * np.sqrt(x)) @ transform / d
        digit = np.exp(2j * pi * np.outer(np.arange(q), a + paths) / q) / sqrt(q)
        kraus[msg, a] = coeff[:, None, :] * digit
    flat = kraus.reshape(-1, d)
    check("hybrid completeness", adjoint(flat) @ flat - np.eye(d))
    p = np.sum(np.abs(kraus.diagonal(axis1=2, axis2=4))**2, axis=(0, 1, 2))

    if balanced:
        lengths = [len(band) for band in intervals]
        expected_p = q * sum(h*h for h in lengths) / d**2
        expected_v = q * sum(sin(pi*h/d) for h in lengths) / (d * sin(pi/d))
    else:
        u = z * (1 - 1/K)
        expected_p = (sqrt((1-u)/K) + sqrt((1 - 1/K)*u))**2
        unsoftened = sin(pi/K) / ((d/K) * sin(pi/d))
        expected_v = (1-z) * unsoftened
        bound = unsoftened - u * sin(pi/K) * tan(pi/(2*d))
    check("hybrid success", p - expected_p)
    visibilities, signals = [], []
    for i in paths:
        j = (i + 1) % d
        # Discard a and g. A single unitary may depend only on m and (i,j).
        block = np.einsum("magc,mage->mce", kraus[..., i], kraus[..., j].conj())
        left, singular, vh = np.linalg.svd(block)
        v = singular.sum()
        visibilities.append(v)
        check("hybrid visibility", v - expected_v)
        if not balanced:
            check("hybrid bound excess", max(0, v - bound))
        signals.append(ports(kraus, i, j, left @ vh, expected_v))
    plus, minus, zero = np.array(signals).min(axis=0)
    print(case, f"p={min(p):.10f} v={min(visibilities):.10f}",
          f"+={plus:.10f} -={minus:.10f} zero={zero:.10f}")


def five_paths():
    global case
    case = "five paths"
    omega = np.exp(2j * pi/5)
    a, b, c, d, e, f = np.eye(6)  # 0A, 0B, 0C, 1A, 1B, 1C
    u = np.column_stack(((a + f)/sqrt(2), d, b, -e, c))
    iso = u @ (omega ** np.outer(np.arange(5), np.arange(5))) / sqrt(5)
    check("five isometry", adjoint(iso) @ iso - np.eye(5))
    cols = iso.T.reshape(5, 2, 3)
    blocks = cols @ adjoint(np.roll(cols, -1, axis=0))
    v = np.linalg.svd(blocks, compute_uv=False).sum(axis=1)
    check("five visibility", v - (2 + 2*sqrt(2)*cos(pi/5))/5)
    middle, upper = (2 + abs(2 + omega))/5, (3 + 2*cos(pi/5))/5
    if not (max(v) < middle < upper):
        failures.append("five paths strict order")
    print(case, f"v={min(v):.10f} middle={middle:.10f} upper={upper:.10f}")


def memory(d, e, n, copied):
    global case
    case = f"memory {d=} {e=} {n=} {copied=}"
    effects, reports = [], []
    for i in range(d):
        ends = np.array([i, (i + 1) % d])
        for bits in product([0, 1], repeat=1 if copied else n):
            probs = [np.prod([1-e if bit == side else e for bit in bits])/2
                     for side in (0, 1)]
            rows = np.zeros((2, d))
            rows[:, ends] = np.sqrt(np.array(probs)/2) * [[1, 1], [1, -1]]
            effects.append(rows[:, :, None] * rows[:, None, :])
            reports.append(ends[list(bits * n if copied else bits)])
    effects = np.stack(effects, axis=1)
    check("memory completeness", effects.sum(axis=(0, 1)) - np.eye(d))
    prob = np.diagonal(effects.sum(axis=0), axis1=1, axis2=2)
    wrong = np.array(reports)[:, :, None] != np.arange(d)
    errors = (prob[:, None, :] * wrong).sum(axis=0)
    check("memory reader error", errors - e)
    v = signed_scores(effects)
    factor = sqrt(e * (1-e))
    check("memory copied" if copied else "memory fresh given edge",
          v - (factor if copied else (2*factor)**n/2))
    print(case, f"max_error={errors.max():.10f} v={v.min():.10f}")


if __name__ == "__main__":
    for d, t in product((8, 4, 6, 10, 12, 14), (1/16, 1, 16)):
        binary(d, t)
    for config in ((8, 2, 1), (8, 4, 1), (8, 1, 2), (12, 1, 2),
                   (12, 3, 1), (18, 1, 3), (16, 2, 2)):
        for z in (0, 1/4, 1):
            hybrid(*config, z)
    for config in ((10, 1, 2), (14, 2, 2), (7, 3, 1)):
        hybrid(*config, 0, balanced=True)
    five_paths()
    for config in product((5, 8), (1/10, 1/4), (1, 2, 4), (False, True)):
        memory(*config)
    print("\nMaximum absolute residuals or excesses")
    for label, value in sorted(worst.items()):
        print(f"{label:34s} {value:.5g}")
    if failures:
        raise SystemExit("FAIL\n" + "\n".join(failures))
    print(f"PASS at absolute tolerance {TOL:g}")
