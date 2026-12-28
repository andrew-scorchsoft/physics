"""D197, P24. Can a scheduled test distinguish identical passive archives?
Run with Python 3 and NumPy. See FREEZE.md for the protocol and tolerance.
"""
from itertools import product

import numpy as np

FLAGS = ((0, 0), (1, 0), (0, 1), (1, 1))
LAWS = np.array([[1, 3, 1, 3], [9, 3, 1, 3]]) / np.array([[8], [16]])
WORDS = range(8)
TOL = 1e-10


def xor(state, axis):
    """Source controls the bitwise XOR on one three-bit target."""
    for i in WORDS:
        state[i] = np.take(state[i], np.arange(8) ^ i, axis=axis - 1)


def simulate(enabled, hops, steps, extra, word):
    """Axes are source, A, B, extra and flag. None means coherent input."""
    state = np.zeros((8, 8, 8, 8, 2))
    if word is None:
        state[:, 0, 0, 0, 0] = 1 / np.sqrt(8)
    else:
        state[word, 0, 0, 0, 0] = 1
    for axis, write in enumerate((*enabled, extra), 1):
        if write:
            xor(state, axis)
    # One travelling register per line. Swapping it through empty sites
    # changes its location only. Returned registers wait at the source.
    location = list(hops)
    for _ in range(steps):
        location = [max(0, r - 1) for r in location]
    local = [j + 1 for j in range(2) if enabled[j] and location[j] == 0]
    for axis in local:
        xor(state, axis)

    # Controlled flag flip: (I-P) tensor I + P tensor X, P=|+><+|.
    projected = state.mean(axis=0, keepdims=True)
    state += projected[..., ::-1] - projected
    for axis in local:
        xor(state, axis)
    return state**2


def integer_paths(enabled, hops, steps, extra, word):
    """Second method: sum integer paths through H^3, zero test, H^3.

    Each pair of real Hadamard layers contributes an overall 1/8.
    Read out the original word on distant copies and the final word
    on returned copies. Paths sharing a final outcome add coherently.
    """
    counts = np.zeros((8, 8, 8, 8, 2), dtype=np.int64)
    inputs = WORDS if word is None else [word]
    for initial, final, middle in product(inputs, WORDS, WORDS):
        a, b = [0 if not on else final if delay <= steps else initial
                for on, delay in zip(enabled, hops)]
        key = final, a, b, initial if extra else 0, int(middle == 0)
        counts[key] += (-1) ** (((initial ^ final) & middle).bit_count())
    return counts**2 / (64 * len(inputs))


def check(enabled, hops, steps, extra):
    worst = 0.0
    flags = []
    for word in (None, *WORDS):
        prob = simulate(enabled, hops, steps, extra, word)
        exact = integer_paths(enabled, hops, steps, extra, word)
        worst = max(worst, abs(prob - exact).max(), abs(prob.sum() - 1))
        flags.append(prob[..., 1].sum())
        if word is None:
            continue
        for axis, (on, delay) in enumerate(((1, 0), *zip(enabled, hops), (extra, 4))):
            if on:
                error = 1 - prob.take(word, axis=axis).sum()
                target = 7 / 32 if delay <= steps else 0
                worst = max(worst, abs(error - target))
    gap = flags[0] - np.mean(flags[1:])
    recovered = all(not on or delay <= steps for on, delay in zip(enabled, hops))
    target = 7 / 8 if recovered and not extra else 0
    return gap, max(worst, abs(gap - target))


def main():
    # The non-empty passive mark intensities should coincide exactly.
    np.testing.assert_array_equal(LAWS[0, 1:], 2 * LAWS[1, 1:])
    worst = 0.0
    for hops, steps in product(((1, 3), (3, 1)), range(4)):
        gaps = []
        for extra in (False, True):
            conditional = []
            for enabled in FLAGS:
                gap, err = check(enabled, hops, steps, extra)
                worst = max(worst, err)
                conditional.append(gap)
            measured = LAWS @ conditional
            recovered = [all(not on or delay <= steps for on, delay in zip(f, hops))
                         for f in FLAGS]
            expected = (7 / 8) * (LAWS @ recovered) * int(not extra)
            worst = max(worst, abs(measured - expected).max())
            gaps.extend(measured)
        print(f'{hops} T={steps}  I {gaps[0]:.9f}  II {gaps[1]:.9f}'
              f'  extra I {gaps[2]:.9f}  extra II {gaps[3]:.9f}')
    print(f'Maximum absolute discrepancy {worst:.4g}')
    print('P24', 'PASS' if worst <= TOL else 'FAIL')


if __name__ == '__main__':
    main()
