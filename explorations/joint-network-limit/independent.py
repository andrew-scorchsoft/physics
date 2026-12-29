"""P46 at dd20d7db. Independent seed enumeration and state-vector replay.

Run python independent.py > independent.txt. Requires NumPy. No random draws.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import ceil, comb, cos, e, isqrt, log, pi

import numpy as np


def graph(n, switched):
    adj = [{(i + d) % n for d in (-2, -1, 1, 2)} for i in range(n)]
    if switched:
        for a, b in [(0, n-2), (1, 3), (0, 3), (1, n-2)]:
            adj[a] ^= {b}
            adj[b] ^= {a}
    assert all(len(row) == 4 and i not in row for i, row in enumerate(adj))
    return adj


def audits(adj, radius, u=0, w=2):
    # Endpoints of all walks of exactly k steps, keeping multiplicities.
    # Compare the union for 0..k against an independent flood with waiting.
    radii = [1, isqrt(radius), radius, 2*radius]
    sizes = {k: [] for k in radii}
    for root in range(len(adj)):
        paths = Counter({root: 1})
        seen = flood = {root}
        for k in range(1, 2*radius+1):
            new = Counter()
            for x, count in paths.items():
                for y in adj[x]:
                    new[y] += count
            paths = new
            seen = seen | set(paths)
            flood = flood.union(*(adj[x] for x in flood))
            assert flood == seen and sum(paths.values()) == 4**k
            if k in sizes:
                sizes[k].append(len(flood))
            if root == u and k == 1:
                direct = F(paths[w], 4)
            if root == u and k == 2:
                hit = F(paths[w], 16)
    print("  flood sizes by root", sizes)
    assert all(count == len(adj) for count in sizes[radius])
    # Each source belongs to every full ball. Thus sum of all weights
    # is at most one, and one unit on a single reader attains it.
    print("  full packing 1, target", F(len(adj), 5*radius), "pass", 5*radius >= len(adj))
    return hit, hit + direct  # No loop can hit w at both times.


def state(n, switched):
    print(" switched", switched)
    adj = graph(n, switched)
    hit, ever = audits(adj, ceil(log(n)**2))
    closed = [row | {i} for i, row in enumerate(adj)]
    masks = [sum(1 << j for j in row) for row in closed]
    frames = 1 << n
    misses = Counter()
    for seeds in range(frames):
        word = sum(1 << i for i, sources in enumerate(masks) if not sources & seeds)
        misses[word] += 1
    hist = [0]*(n+1)
    for word, count in misses.items():
        hist[word.bit_count()] += count
    print("  miss histogram 0..N", hist)
    one = [sum(count for word, count in misses.items() if word & (1 << i))
           for i in range(n)]
    overlaps = Counter()
    shuffled = 0
    for i, j in permutations(range(n), 2):
        pair = (1 << i) | (1 << j)
        total = sum(count for word, count in misses.items() if word & pair == pair)
        overlap = len(closed[i] & closed[j])
        overlaps[overlap] += 1
        assert F(total, frames) == F(1, 2**(10 - overlap))
        shuffled += total  # Every ordered assignment occurs (n-2)! times.
        if i == 0 and j == 2:
            actual = F(total, frames)
    print("  closed U,W overlap", len(closed[0] & closed[2]),
          "ordered pair histogram", sorted(overlaps.items()))
    assert shuffled == sum(k*(k-1)*v for k, v in enumerate(hist))
    # Independent Cartesian products counted by multiplication, no sampling.
    triggers = dict(real=actual, shuffled=F(shuffled, frames*n*(n-1)),
                    split=F(one[0]*one[2], frames**2),
                    unbiased=F(sum(coin == 0 for coin in range(1024)), 1024))
    print("  triggers", " ".join(f"{k}={v}" for k, v in triggers.items()))
    return triggers, [actual, hit, ever, F(hist[n], frames)]


def trial(n):
    print("N", n, "held out" if n >= 14 else "training fixture")
    (left, x), (right, y) = (state(n, bit) for bit in (False, True))
    print(" statistics: pair, step 2, hit by step 2, all")
    baseline = [(a+b)/2 for a, b in zip(x, y)]
    print("  baseline", *baseline)
    for mode in left:
        weights = [(1-left[mode]+right[mode])/2, (left[mode]+1-right[mode])/2]
        data = [weights[0]*a + weights[1]*b for a, b in zip(x, y)]
        shift = [a-b for a, b in zip(data, baseline)]
        print(" ", mode, "weights", *weights, "law", *data, "shift", *shift)
        assert data[-1] == F(1, 2**n)
        if mode == "real":
            assert shift == [-F(1, 32768), -F(1, 4096), -F(1, 4096), 0]
        if mode in ("split", "unbiased"):
            assert weights == [F(1, 2)]*2 and not any(shift)


def packet(m):
    # The first component in each factor is the vacuum.
    levels = np.array([0.] + [1 + j*pi/4 for j in range(m+1)])
    f = np.sqrt([0.] + [comb(m, j)/(2**m) for j in range(m+1)])
    b = np.exp(-1j*levels)*f
    v = np.kron(b, b.conj())
    vacuum = np.eye(m+2)[0]
    initial = np.kron(vacuum, b.conj())
    energy = np.add.outer(levels, levels).ravel()

    def reflect(x):
        return x - 2*np.vdot(v, x)*v

    def translate(x, t):
        return reflect(np.exp(1j*t*energy)*reflect(x))

    q = cos(pi/8)**m
    # The binomial expansion gives |<f,f_t>|=|cos(pi*t/8)|^m,
    # decreasing on [1,2]. Verify the values by summing amplitudes.
    times = np.linspace(1, 2, 1025)
    vals = abs(np.sum((f*f)*np.exp(1j*np.outer(times, levels)), axis=1))
    assert np.max(abs(vals - np.cos(pi*times/8)**m)) < 1e-10
    assert abs(max(vals) - q) < 1e-10
    print(f"m={m} {'held out' if m >= 31 else 'training fixture'} "
          f"max autocorrelation={max(vals):.14f} q^m={q:.14f}")
    for t in (0, 1/3, 1, 2, e, -1, 7/5):
        prior = translate(initial, -t).reshape(m+2, m+2)
        after = np.kron(f, prior[0])  # |f><vac| tensor I
        dressed = translate(after, t)
        target = np.kron(np.exp(1j*t*levels)*f, b.conj())
        distance = np.linalg.norm(dressed-target)
        assert abs(np.linalg.norm(dressed) - 1) < 1e-10
        limit = 4*q if t >= 0 else 2 - 2*q
        print(f"  t={t:.14f} norm={distance:.14f} "
              f"{'<=' if t >= 0 else '>='} {limit:.14f}",
              "held-out setting" if t == 7/5 else "scheduled")
        assert distance <= limit+1e-10 if t >= 0 else distance >= limit-1e-10


if __name__ == "__main__":
    for size in (9, 11, 14, 17):
        trial(size)
    for degree in (4, 9, 17, 31, 64):
        packet(degree)
    print("All independent P46 assertions passed.")
