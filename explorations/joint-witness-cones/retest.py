"""Independent P43 replay. Run with Python 3 and NumPy, no input files.

Use fair-bit subcube counts, adjacency powers and a forward HMM filter.
All discrete quantities are exact. Float64 only enters with square roots
and the Hermitian eigensolver. The extra channel check is outside P43.
OpenAI Codex, 29 December 2026.
"""
from fractions import Fraction as F
from itertools import product
from math import sqrt
import numpy as np


def near(a, b):
    assert abs(a - b) <= 1e-12, (a, b)


def switch(a, old, new):
    b = a.copy()
    for i, j in old + new:
        assert b[i, j] == ((i, j) in old)
        b[i, j] = b[j, i] = 1 - b[i, j]
    assert (b.sum(axis=0) == 4).all()
    return b


# A source variable has an independent identity (call, site).
# Both ten-bit calls remain on tape even when the predicate ignores call 2.
def miss(a, v, call, private=False):
    sites = range(5) if private else np.flatnonzero(a[v] + np.eye(len(a), dtype=int)[v])
    return {(call, v if private else None, int(s)) for s in sites}


def probability(*zero_sets):
    return F(1, 2 ** len(set.union(*zero_sets)))


def probe(a, carrier, bank):
    assert bank in 'XY'
    # Integer counts of paths including the zero-length and one-step paths for A.
    if carrier == 'A':
        return tuple(map(int, ((np.eye(10, dtype=int) + a) @
                               (np.eye(10, dtype=int) + a))[0] > 0))
    assert carrier == 'B'
    return tuple(F(int(x), 16) for x in (a @ a)[0])


def feedback():
    complete = np.equal.outer(np.arange(10) // 5, np.arange(10) // 5).astype(int)
    u = switch(complete - np.eye(10, dtype=int), [(1, 2), (6, 7)], [(1, 6), (2, 7)])
    v = switch(u, [(0, 3), (6, 8)], [(0, 8), (3, 6)])
    substrate = np.maximum(u, v)
    fresh, floods, hits = [], [], []
    for index, a in enumerate((u, v)):
        readers = [miss(a, r, 1) for r in (0, 5)]
        assert all(probability(x) == F(1, 32) for x in readers)
        fresh.append(probability(*readers))
        gate = substrate.copy()
        for i, j in ([(0, 3), (6, 8)] if index else [(0, 8), (3, 6)]):
            gate[i, j] = gate[j, i] = 0
        assert substrate[0, 3] == 1 and a[0, 3] == 1 - index
        for routing, bank in product((a, gate), 'XY'):
            # One-step source influence and BX before two-step probes.
            for r in (0, 5):
                assert miss(routing, r, 1) == miss(a, r, 1)
            assert np.array_equal(routing[0], a[0])
            for carrier in 'AB':
                assert probe(routing, carrier, bank) == probe(a, carrier, 'X')
        flood, walk = probe(a, 'A', 'X'), probe(a, 'B', 'Y')
        assert sum(walk) == 1
        floods.append(sum(flood))
        hits.append(walk[5])
        print('UV'[index], 'joint', fresh[-1], 'flood', ''.join(map(str, flood)),
              'walk counts /16', [int(x*16) for x in walk])
    assert fresh == [F(1, 1024), F(1, 512)] and max(fresh) < F(1, 32)
    assert floods == [7, 10] and hits == [0, F(1, 16)]
    # Propagate the full prior, including no-switch histories, then read fresh probes.
    for mode in ('shared', 'private', 'locked'):
        means = []
        for split in (False, True):
            posterior = [0, 0]
            for i, a in enumerate((u, v)):
                p = probability(miss(a, 0, 1, mode == 'private'),
                                miss(a, 5, 1 + int(split), mode == 'private'))
                if split or mode == 'private':
                    assert p == F(1, 1024)
                posterior[i] += (1 - p) / 2
                posterior[i if mode == 'locked' else 1-i] += p / 2
            assert sum(posterior) == 1
            assert posterior[0] == F(1, 2) + F(int(mode == 'shared' and not split), 2048)
            new_loss = [F(1, 1024)] * 2 if mode == 'private' else fresh
            means.append([sum(p*x for p, x in zip(posterior, rewards))
                          for rewards in ([1, 0], new_loss, floods, hits)])
        gaps = [x-y for x, y in zip(*means)]
        expected = [F(1, 2048), -F(1, 2**21), -F(3, 2048), -F(1, 32768)]
        assert gaps == (expected if mode == 'shared' else [0]*4)
        print(mode, 'joint minus split (U, fresh loss, flood, hit)', *gaps)
    # Capacity per probe. Last ten latches are its final mask, before any export.
    print('Two ticks per carrier/bank:', 2*10*4, 'link slots,', 3*10,
          'latches incl. final mask. B choices:', 2*2, 'active or', 2*2*10,
          'all-site bits. Two masks:', 2*10, 'bits.')


def octahedron():
    adjacency = np.array([[int(i//2 != j//2) for i in range(6)] for j in range(6)])
    cones = [miss(adjacency, v, 1) for v in range(6)]
    assert all(probability(c) == F(1, 32) for c in cones)
    assert probability(*cones) == F(1, 64)
    # Matching feasible primal and dual objectives certify both optima.
    sources = set.union(*cones)
    pack = [F(1, len(c)) for c in cones]
    cover = {u: F(1, sum(u in c for c in cones)) for u in sources}
    assert all(sum(t for t, c in zip(pack, cones) if u in c) <= 1 for u in sources)
    assert all(sum(cover[u] for u in c) >= 1 for c in cones)
    assert sum(pack) == sum(cover.values()) == F(6, 5)
    print('Octahedron marginal, joint, primal = dual:', probability(cones[0]),
          probability(*cones), sum(pack))


def likelihoods(f, m):
    # Each table row is an observable word. Columns are paths, not orientations.
    # Integer weights implement transition matrix [[4-2f,2f],[2f,4-2f]] / 4.
    flip = int(2*f)
    assert flip == 2*f
    transition = np.array([[4-flip, flip], [flip, 4-flip]], dtype=np.int64)
    words = np.array(list(product(range(5), repeat=m)))
    paths = np.arange(5)
    forward = np.ones((len(words), 5, 2), dtype=np.int64)
    for letter in words.T:
        delta = (letter[:, None] - paths) % 5
        emission = 3*(delta == 0)[:, :, None] + (delta[:, :, None] == [1, 4])
        forward = (forward @ transition) * emission
    counts = forward.sum(axis=-1)
    denominator = 2 * 16**m
    assert (counts.sum(axis=0) == denominator).all()
    valid = counts.any(axis=1)
    return words[valid], counts[valid] / denominator


def distance_checks(words, probabilities, b1, b2):
    # Actual output difference with uniform pure input, tracing out the record.
    amplitudes = np.sqrt(probabilities / 5)
    blocks = amplitudes[:, :, None]*amplitudes[:, None, :] * (1 - np.eye(5))
    full = abs(np.linalg.eigvalsh(blocks)).sum()/2
    ret = np.zeros((len(words), 25))
    for row, word in enumerate(words):
        support = set(map(int, word))
        g = next(iter(support)) if len(support) == 1 else next(
            (j for j in range(5) if support == {(j+2) % 5, (j+3) % 5}), 0)
        for i in range(5):
            ret[row, 5*i + (i+g) % 5] = amplitudes[row, i]
    rho = ret.T @ ret
    difference = rho * np.kron(1 - np.eye(5), np.ones((5, 5)))
    compressed = abs(np.linalg.eigvalsh(difference)).sum()/2
    u = (3/4)**words.shape[1]
    formula = b1 - 2*sqrt(u*b2) + (b2 + sqrt(b2*b2 + 8*u*b2))/2
    near(np.trace(rho), 1)
    near(full, formula)
    near(compressed, formula)
    return compressed, max(abs(full-formula), abs(compressed-formula))


def markov():
    # A deterministic injection (one guess into four equal guesses).
    repeated = {(j,)*4: np.array([6 if i == j else int((i-j) % 5 in (1, 4))
                                  for i in range(5)]) / 8 for j in range(5)}
    copy = sum(sqrt(v[0]*v[1]) for v in repeated.values())
    near(copy, sqrt(3/8))
    print('Copied adjacent affinity:', copy)
    cases = [(F(0), (sqrt(3)/4)**4 * (7+sqrt(2))),
             (F(1, 2), 9*(23+3*sqrt(6)+2*sqrt(30)+3*sqrt(3))/2048),
             (F(1), 9/64)]
    print('f m adjacent distance-two D(compressed) max |D - formula|')
    for f, expected in cases:
        for m in range(1, 7):
            words, p = likelihoods(f, m)
            roots = np.sqrt(p)
            b1, b2 = (roots.T @ roots)[0, 1:3]
            if m == 4:
                near(b1, expected)
                near(b2, float((1-f/2)**3/512))
            if m == 2:
                near(p[(words[:, 0] != 0) ^ (words[:, 1] != 0), 0].sum(), 3/8)
                near(p[np.all(words != 0, axis=1) & (words[:, 0] != words[:, 1]), 0].sum(),
                     float(f/32))
            distance, error = distance_checks(words, p, b1, b2)
            print(f'{str(f):>3} {m} {b1:.13f} {b2:.13f} {distance:.13f} {error:.2g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    feedback()
    octahedron()
    markov()
    print('PASS. Synthetic tests only.')
