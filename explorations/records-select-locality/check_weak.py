"""Independent numerical check of D211, SUPPLEMENT.md at 3696ea64.

OpenAI Codex. Run with Python 3 and NumPy. No project code is imported.
"""

import math
import random
from collections import Counter
from itertools import combinations, product

import numpy as np

TOL = 1e-10
ZERO, ONE = np.eye(2)
PLUS = (ZERO + ONE) / math.sqrt(2)


def prepare(s, a=None):
    """Pure state with axes S, A, B, fresh reset qubit. Bit 0 has weight 1."""
    blank = np.eye(len(s))[0]
    return np.einsum('s,a,b,e->sabe', s, blank if a is None else a, blank, ZERO)


def call(state, phase):
    """Apply W dagger, the two controlled XORs, then W, as separate gates."""
    w = phase[None, :, None, None]
    x = w.conj() * state
    for s in range(len(phase)):
        indices = np.arange(len(phase)) ^ s
        x[s] = x[s, indices][:, indices]
    return w * x


def returned(s, phase, conjugate_reset=False):
    x = call(prepare(s), phase)
    w = phase[None, :, None, None]
    if conjugate_reset:
        x = w.conj() * x
    # Swap A's least significant qubit with the fresh qubit. Nothing acts
    # on the latter thereafter, and the partial trace discards it.
    d = len(s)
    x = x.reshape(d, d // 2, 2, d, 2).swapaxes(2, 4).reshape(x.shape)
    if conjugate_reset:
        x = w * x
    return call(x, phase)


def reduced(state, keep):
    """Partial trace. List axes in S, A, B order, MSB first, then reset qubit."""
    x = state.reshape((2,) * (state.size.bit_length() - 1))
    discard = [axis for axis in range(x.ndim) if axis not in keep]
    rho = np.tensordot(x, x.conj(), axes=(discard, discard))
    m = 2 ** len(keep)
    return rho.reshape(m, m)


def distance(left, right, keep):
    delta = reduced(left, keep) - reduced(right, keep)
    return np.linalg.svd(delta, compute_uv=False).sum() / 2


def two_blocks():
    # In each two-bit register the receiver is the high bit (axis 0).
    for units in (1, 2, 4, 6, 8, -3):
        theta = math.pi * units / 12
        phases = np.array([1, 1, 1, np.exp(1j * theta)])
        alpha = abs(theta)
        p = 1 if alpha <= math.pi / 2 else 1 / (1 - math.cos(alpha))
        source = np.kron([math.sqrt(1 - p), math.sqrt(p)], ZERO)
        full = [call(prepare(source, np.kron(PLUS, a)), phases) for a in (ZERO, ONE)]
        blank = [call(prepare(np.kron(PLUS, s)), phases) for s in (ZERO, ONE)]
        echo = [returned(np.kron(PLUS, ONE), w) for w in (phases, np.ones(4))]
        tag = f'{units:+d} pi/12'
        half = math.sin(alpha / 2)
        yield tag, 'full', distance(*full, (0, 2, 4)), math.sin(min(alpha, math.pi / 2))
        yield tag, 'blank', distance(*blank, (0, 2, 4)), half
        yield tag, 'echo', distance(*echo, (0,)), half


def three_blocks():
    phases = np.ones(8, dtype=complex)
    phases[1::2] = np.exp(2j * math.pi * (np.arange(4) % 3) / 3)
    for support in ((0, 1), (1, 2), (0, 2), (0, 1, 2)):
        s = np.zeros(8)
        s[2 * np.array(support) + 1] = 1 / math.sqrt(len(support))
        ref = returned(s, np.ones(8))
        for conjugate in (False, True):
            kind = 'conjugated' if conjugate else 'ordinary'
            observed = distance(returned(s, phases, conjugate), ref, (0, 1, 2))
            target = 1 if len(support) == 3 else math.sqrt(3) / 2
            yield str(support), kind, observed, 0 if conjugate else target


def maxima(table, n, period):
    """Exact principal residues on each Boolean square, maximised per pair."""
    for i, j in combinations(range(n), 2):
        u, v = 1 << i, 1 << j
        residues = []
        for y in range(2 ** n):
            if (y & u) and not (y & v):
                k = table[y ^ v] + table[y ^ u] - table[y] - table[y ^ u ^ v]
                r = k % period
                residues.append(r - period if 2 * r > period else r)
        yield max(map(abs, residues))


def coverage():
    # Integer exponents of -1 for each of the eight labelled graphs.
    edges = [3, 5, 6]
    graph = []
    for flags in product((0, 1), repeat=3):
        table = [sum(f for f, edge in zip(flags, edges) if x & edge == edge)
                 for x in range(8)]
        graph.extend(maxima(table, 3, 2))
    yield 'graphs', graph, 2
    for seed in (211, 797, 20261229):
        rng = random.Random(seed)
        table = [rng.randrange(97) for _ in range(16)]
        yield str(seed), list(maxima(table, 4, 97)), 97


def main():
    failures = []
    rows = [*two_blocks(), *three_blocks()]
    errors = []
    print('P31 numerical tests: case, test, observed, predicted, absolute error')
    for tag, kind, observed, predicted in rows:
        error = abs(observed - predicted)
        errors.append(error)
        line = f'{tag:11s} {kind:11s} {observed:.17g} {predicted:.17g} {error:.4g}'
        print(line)
        if not error <= TOL:
            failures.append(line)
    print(f'{len(rows)} distances, max error {max(errors):.6g}')
    if len(rows) != 26:
        failures.append('Missing supplemental distances')

    print('Original endpoint coverage (retrospective):')
    total = Counter()
    for name, values, period in coverage():
        # 2*pi*|residue|/period >= pi/2 iff 4*|residue| >= period.
        counts = Counter('zero' if v == 0 else 'unit' if 4*v >= period else 'interior'
                         for v in values)
        print(name, 'absolute maxima', values, 'mod', period, dict(counts))
        total.update(counts)
    print('All cases', dict(total))
    if total != {'zero': 12, 'unit': 30}:
        failures.append('Unexpected endpoint counts')
    if failures:
        raise SystemExit('Failures:\n' + '\n'.join(failures))
    print('No failures.')


if __name__ == '__main__':
    main()
