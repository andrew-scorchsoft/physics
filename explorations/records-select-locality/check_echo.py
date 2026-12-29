"""Independent numerical test of FREEZE.md at fd75fcf875f0. OpenAI Codex.

Run python check_echo.py with NumPy. All registers are ordered S, A, B.
The dynamics use full state vectors. Only the predictions use the ratio.
"""
import itertools as it
import math
import platform
import random
from collections import Counter
from fractions import Fraction

import numpy as np

TOL = 1e-10
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
RESET = (np.array([[1, 0], [0, 0]]), np.array([[0, 1], [0, 0]]))
DEPHASE = (np.diag([1, 0]), np.diag([0, 1]))


def tables():
    edges = list(it.combinations(range(3), 2))
    for flags in it.product((0, 1), repeat=3):
        graph = set(it.compress(edges, flags))
        signs = [(-1)**sum(((a >> i) & (a >> j) & 1) for i, j in graph)
                 for a in range(8)]
        yield 'graph ' + ''.join(map(str, flags)), 3, np.array(signs), graph
    for seed in (211, 797, 20261229):
        rng = random.Random(seed)
        k = np.array([rng.randrange(97) for _ in range(16)])
        yield f'seed {seed}', 4, np.exp(2j * np.pi * k / 97), None


def call(psi, d):
    """W-dagger, then the two XORs (their own inverse), then W."""
    s, a, b = np.ogrid[:len(d), :len(d), :len(d)]
    vec = psi * d[None, :, None].conj()
    return vec[s, a ^ s, b ^ s] * d[None, :, None]


def bit_axis(n, register, j):
    # For a NumPy reshape the last axis in each register is bit 0.
    return (register + 1) * n - 1 - j


def channel(branches, n, j, operators):
    """Apply a channel to A_j. Keep each unnormalised Kraus branch."""
    axis = bit_axis(n, 1, j)
    result = []
    for psi in branches:
        for op in operators:
            tensor = np.tensordot(op, psi.reshape([2] * (3*n)), axes=(1, axis))
            result.append(np.moveaxis(tensor, 0, axis).reshape(psi.shape))
    return result


def reduced(psi, n, registers, j):
    """Keep bit j of each listed register and trace out the rest."""
    axes = [bit_axis(n, r, j) for r in registers]
    tensor = np.moveaxis(psi.reshape([2] * (3*n)), axes, range(len(axes)))
    matrix = tensor.reshape(2**len(axes), -1)
    return matrix @ matrix.conj().T


def ratio(d, y, i, j):
    u, v = 1 << i, 1 << j
    return (d[y ^ v] * d[y ^ u]) / (d[y] * d[y ^ u ^ v])


def receiver(d, n, i, j, context, sender, p):
    """Construct the witness product input in the computational basis."""
    psi = np.zeros((len(d),)*3, complex)
    for s, a in it.product((0, 1), repeat=2):
        address = context | (sender << i) | (a << j)
        psi[s << j, address, 0] = math.sqrt((p if s else 1-p) / 2)
    return reduced(call(psi, d), n, (0, 1, 2), j)


def check_table(name, n, d, graph):
    counts = Counter()
    errors = Counter()
    failures = []

    def check(kind, actual, expected, case):
        counts[kind] += 1
        gap = float(abs(actual - expected))
        if not math.isfinite(gap) or gap > TOL:
            failures.append(f'{name} {case} {kind} got {actual}, expected {expected}')
        errors[kind] = max(errors[kind], gap)

    blank = np.zeros((len(d),)*3, complex)
    for s in range(len(d)):
        psi = blank.copy()
        psi[s, 0, 0] = 1
        check('copy', abs(call(psi, d)[s, s, s])**2, 1, s)

    for i, j in it.permutations(range(n), 2):
        contexts = [a for a in range(len(d)) if not a & ((1 << i) | (1 << j))]
        for a in contexts:
            y = a | (1 << i)
            z = ratio(d, y, i, j)
            case = (i, j, y)
            if graph is not None:
                check('sign', z, -1 if tuple(sorted((i, j))) in graph else 1, case)
            psi = blank.copy()
            psi[[y, y ^ (1 << j)], 0, 0] = 1 / math.sqrt(2)
            first = [call(psi, d)]
            reset = channel(first, n, i, RESET)
            for mode, branches, expected in (
                ('reset', reset, z),
                ('no reset', first, 1),
                ('dephase', channel(first, n, j, DEPHASE), 0),
                ('both', channel(reset, n, j, DEPHASE), 0),
            ):
                rho = sum(reduced(call(v, d), n, (0,), j) for v in branches)
                x, y_obs = (np.trace(rho @ op) for op in (X, Y))
                check('trace', np.trace(rho), 1, (case, mode))
                check('X', x, expected.real, (case, mode))
                check('Y', y_obs, expected.imag, (case, mode))
                check(mode, x + 1j*y_obs, expected, case)

        if i < j:
            alpha, a = max((abs(np.angle(ratio(d, c | (1 << i), i, j))), c)
                           for c in contexts)
            p = 1 if alpha <= math.pi/2 else 1 / (1 - math.cos(alpha))
            r0, r1 = [receiver(d, n, i, j, a, bit, p) for bit in (0, 1)]
            for bit, rho in enumerate((r0, r1)):
                check('trace', np.trace(rho), 1, (i, j, a, bit))
            distance = abs(np.linalg.eigvalsh(r0 - r1)).sum() / 2
            check('distance', distance, math.sin(min(alpha, math.pi/2)), (i, j, a))
    return counts, errors, failures


def matching(feedback):
    # Pair port 0 with each possible partner. The remaining pair is forced.
    matchings = [((0, p), tuple(q for q in (1, 2, 3) if q != p)) for p in (1, 2, 3)]
    outcomes = list(it.product((0, 1), repeat=2))
    repeats = []
    verified = []
    for first, draw, bits1, bits2 in it.product(matchings, matchings, outcomes, outcomes):
        # A pre-drawn independent matching is ignored when feedback keeps the first.
        second = first if feedback and all(bits1) else draw
        repeats.append(first == second)
        if all(bits1) and all(bits2):
            verified.append(first == second)
    return tuple((sum(x), len(x), Fraction(sum(x), len(x))) for x in (repeats, verified))


def main():
    print(f'Python {platform.python_version()}, NumPy {np.__version__}')
    counts, worst, failures = Counter(), Counter(), []
    print('Table           copies  contexts  witnesses  largest absolute error')
    for name, n, d, graph in tables():
        total, errors, bad = check_table(name, n, d, graph)
        print(f'{name:16} {total["copy"]:5} {total["reset"]:9} {total["distance"]:10}'
              f'  {max(errors.values()):.6g}')
        counts.update(total)
        for kind, err in errors.items():
            worst[kind] = max(worst[kind], err)
        failures.extend(bad)
    print('Quantity         checks  largest absolute error')
    for kind in counts:
        print(f'{kind:16} {counts[kind]:6}  {worst[kind]:.6g}')
    for feedback, target in ((False, (Fraction(1, 3), Fraction(1, 3))),
                             (True, (Fraction(1, 2), Fraction(1)))):
        for label, (k, size, prob), expected in zip(
                ('all', 'both verified'), matching(feedback), target):
            print(f'feedback={feedback!s:5} {label:13} {k}/{size} = {prob}')
            if prob != expected:
                failures.append(f'feedback={feedback} {label} got {prob}, expected {expected}')
    print(f'Failures (tolerance {TOL:g}, matching exact) = {len(failures)}')
    for failure in failures:
        print(failure)
    return int(bool(failures))


if __name__ == '__main__':
    raise SystemExit(main())
