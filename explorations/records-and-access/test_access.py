"""Direct P48 tests, using Python 3.10+ and NumPy. Run from this directory
with python test_access.py > test_access.txt. See FREEZE.md for the protocol.
OpenAI Codex, 29 December 2026. No fits or sampling noise.
"""

from collections import deque
from fractions import Fraction
from itertools import combinations
from math import isqrt

import numpy as np


SIZES = (16, 64, 256, 1024)
CUTS = (Fraction(1), Fraction(3, 2), Fraction(7, 5))
TOL = 1e-10
failures = []


def check(condition, message):
    if not condition:
        print("FAIL", message)
        failures.append(message)


def adjacency(n, edges):
    neighbours = [set() for _ in range(n)]
    for u, v in edges:
        if u != v:
            neighbours[u].add(v)
            neighbours[v].add(u)
    return neighbours


def tree(neighbours):
    """Root at zero. Return parents, levels and distance labels."""
    parent = {0: None}
    depth = {0: 0}
    layers = [[0]]
    queue = deque([0])
    while queue:
        u = queue.popleft()
        for v in sorted(neighbours[u]):
            if v not in parent:
                parent[v] = u
                depth[v] = depth[u] + 1
                if depth[v] == len(layers):
                    layers.append([])
                layers[depth[v]].append(v)
                queue.append(v)
    return parent, layers, depth


# The only two socket assignments that can change in each candidate are
# the leaf contacts. Other unassigned ports can be filled in any order.
CANDIDATES = [(0, 1, 2, 3, 4), (5, 6, 7, 8, 9)]  # U, V, A, B, W


def complete_graph():
    required = {(2, 9), (4, 7)}
    forbidden = set()
    for u, v, a, b, w in CANDIDATES:
        required.update([(u, v), (u, a), (v, b), (v, w)])
        forbidden.update([(u, b), (v, a)])

    def fill(i, edges):
        graph = adjacency(10, edges)
        if i == 10:
            if len(tree(graph)[0]) == 10:
                yield edges
            return
        # Edges with smaller first endpoint are final. Each list of
        # optional edges with first endpoint i has the same length.
        choices = [(i, j) for j in range(i+1, 10)
                   if len(graph[j]) < 4 and (i, j) not in forbidden | edges]
        for more in combinations(choices, 4 - len(graph[i])):
            yield from fill(i+1, edges.union(more))

    return next(fill(0, required))


def predecessor(target, mask):
    edges = target.copy()
    for i, (u, v, a, b, _) in enumerate(CANDIDATES):
        if mask >> i & 1:
            edges.remove((u, a))
            edges.remove((v, b))
            edges.update([(u, b), (v, a)])
    return edges


def mask_counts(edges):
    # Rows run over all frame seeds. Compute every miss directly at the
    # corresponding reader. For split, take the full Cartesian product.
    seeds = (np.arange(1024)[:, None] >> np.arange(10)) & 1
    graph = adjacency(10, edges)
    check(all(len(row) == 4 for row in graph) and len(tree(graph)[0]) == 10,
          "invalid switch predecessor")
    misses = [~seeds[:, sorted(nbr | {u})].any(axis=1)
              for u, nbr in enumerate(graph)]
    us = sum(misses[u].astype(int) << i
             for i, (u, *_) in enumerate(CANDIDATES))
    ws = sum(misses[w].astype(int) << i
             for i, (*_, w) in enumerate(CANDIDATES))
    blank = ~seeds.any(axis=1)
    masks = {
        "real": us & ws,
        "split": us[:, None] & ws[None, :],
        "unbiased": blank[:, None] + (blank[None, :] << 1),
        "locked": np.zeros(1, dtype=int),
    }
    return {arm: [Fraction(int(c), values.size)
                  for c in np.bincount(values.ravel(), minlength=4)]
            for arm, values in masks.items()}


def switches():
    target = complete_graph()
    print("Conditional column on lexicographically first admissible target")
    print(sorted(target))
    print("mask (high bit = second candidate)  real  split  unbiased  locked")
    columns = {arm: 0 for arm in ("real", "split", "unbiased", "locked")}
    for mask in range(4):
        probs = mask_counts(predecessor(target, mask))
        for arm in columns:
            check(sum(probs[arm]) == 1, f"{arm} row {mask}")
            columns[arm] += probs[arm][mask]
        print(f"{mask:02b}", *(probs[arm][mask] for arm in columns))
    print("sum", *columns.values())
    check(columns["locked"] == columns["unbiased"] == 1, "control column")


def parity():
    print("Parallel signs: M, patterns, masks, min/max minus counts on nonempty, quiet")
    for n in range(1, 7):
        counts = []
        for pattern in range(1 << n):
            minus = 0
            for mask in range(1 << n):
                sign = 1
                for j in range(n):
                    if mask >> j & 1:
                        sign *= -1 if pattern >> j & 1 else 1
                # Hadamard recombination: amplitudes (1 ± sign)/2.
                minus += (1 - sign)**2 // 4
            counts.append(minus)
        print(n, len(counts), 1 << n, min(counts[1:]), max(counts[1:]), counts[0])
        check(counts == [0] + [1 << (n-1)] * ((1 << n)-1), f"signs M={n}")


def instrument(n, b):
    # Only store diagonal blocks. Use the positive square roots of the
    # no-click effect and its block-resolved complement. Quiet is a
    # separate one-dimensional input sent to outcome zero with certainty.
    indices = np.arange(n).reshape(-1, b)
    mode = np.exp(-1j * np.pi * indices / 4) / np.sqrt(b)
    projectors = mode[:, :, None] * mode[:, None, :].conj()
    weight = min(1, b/64)
    miss = np.sqrt(weight) * projectors
    click = np.eye(b) + (np.sqrt(1-weight)-1) * projectors
    basis_miss = (abs(miss)**2).sum(axis=1)
    basis_hit = (abs(click)**2).sum(axis=1)
    check(np.max(abs(basis_miss + basis_hit - 1)) <= TOL,
          f"basis normalisation M={n} b={b}")
    check(np.max(abs(basis_miss - 1/64)) <= TOL, f"basis M={n} b={b}")

    def acquire(state):
        quiet, packet = state[0], state[1:].reshape(-1, b, 1)
        # Channel 0 means no click. Each positive index names one block.
        p0 = abs(quiet)**2 + (abs(miss @ packet)**2).sum()
        return np.r_[p0, (abs(click @ packet)**2).sum(axis=(1, 2))]

    quiet = np.zeros(n+1, complex)
    quiet[0] = 1
    check(np.array_equal(acquire(quiet), np.r_[1, np.zeros(n//b)]),
          f"quiet M={n} b={b}")
    return acquire, basis_miss.max()


def detectors():
    print("Detector M b cut maxBasisMiss miss hit copiedBothMiss freshBothMiss "
          "freshDisagree(hit/miss)")
    for n in SIZES:
        for b in (1, 4, 16, 64):
            if b > n:
                continue
            acquire, worst = instrument(n, b)
            for cut in CUTS:
                def prepare():
                    phase = -np.pi * float(cut) * np.arange(n) / 4
                    return np.r_[0j, np.exp(1j * phase) / np.sqrt(n)]

                single = acquire(prepare())
                copied = np.diag(single)
                # Full joint laws with block identities retained. A fresh
                # acquisition starts again on a separately prepared packet.
                fresh = np.outer(single, acquire(prepare()))
                tag = f"M={n} b={b} cut={cut}"
                for law in (copied, fresh):
                    check(abs(law.sum()-1) <= TOL and
                          all(np.max(abs(law.sum(axis=i)-single)) <= TOL
                              for i in (0, 1)), f"pair normalisation {tag}")
                hit = single[1:].sum()
                disagree = fresh[0, 1:].sum() + fresh[1:, 0].sum()
                print(n, b, cut, *(f"{p:.12f}" for p in
                                   (worst, single[0], hit, copied[0, 0],
                                    fresh[0, 0], disagree)))
                omega = np.pi * float(cut-1) / 4
                forecast = min(1, b/64) * abs(
                    np.exp(-1j * omega * np.arange(b)).mean())**2
                check(max(abs(single[0]-forecast), abs(copied[0, 0]-forecast),
                          abs(fresh[0, 0]-forecast**2),
                          abs(disagree-2*forecast*(1-forecast))) <= TOL,
                      f"detector forecast {tag}")
                if b == 64 and cut == 1:
                    check(hit <= TOL, f"dark {tag}")
                if b == 64 and cut == Fraction(7, 5):
                    check(hit > .98, f"bright {tag}")


def networks(n):
    k = n.bit_length()-1
    m = isqrt(n)
    cycle = [(i, (i+j) % n) for i in range(n) for j in (1, 2)]
    torus = [(i, (i+m) % n) for i in range(n)]
    torus += [(i, i//m*m + (i+1) % m) for i in range(n)]

    def shift(size, offset):
        return [(offset+i, offset+(2*i+bit) % size)
                for i in range(size) for bit in (0, 1)]

    twin = shift(n//2, 0) + shift(n//2, n//2) + [(0, n//2)]
    yield "cycle", cycle, n//4, 2*n
    yield "torus", torus, m, 2*n
    yield "shift", shift(n, 0), k, 2*n-3
    yield "twin", twin, k, 2*n-5


def launch(route, graph, buffer):
    # Independent single pulse. Slots are labelled by successive vertices.
    tick = 0
    for u, v in zip(route, route[1:]):
        if v not in graph[u]:
            raise ValueError("absent edge")
        tick += 1
    if buffer:
        tick += 1  # one separate delay slot before registration
    return tick


def routes():
    print("Routing M graph edges d outCopies returnCopies totalRounds "
          "longestDirect longestBuffered (both directions)")
    for n in SIZES:
        for name, edges, expected, count in networks(n):
            graph = adjacency(n, edges)
            size = sum(map(len, graph))//2
            parent, levels, depth = tree(graph)
            d = len(levels)-1
            tag = f"M={n} {name}"
            check(size == count and len(depth) == n and d == expected, tag)
            for bit in (0, 1):
                data = [0]*n
                data[0] = bit
                out = back = 0
                for level in levels[1:]:
                    for v in level:
                        data[v] ^= data[parent[v]]
                        out += 1
                check(data == [bit]*n, f"out {tag}")
                # Return one parity bit per edge. Track its exact support
                # in parallel to check that no site is omitted or repeated.
                support = [1 << v for v in range(n)]
                parity_bit = data.copy()
                for level in levels[:0:-1]:
                    for v in level:
                        p = parent[v]
                        support[p] ^= support[v]
                        parity_bit[p] ^= parity_bit[v]
                        back += 1
                check(support[0] == (1 << n)-1 and parity_bit[0] == sum(data)%2
                      and out == back == n-1, f"return {tag}")
            for v in sorted(range(1, n), key=depth.get):
                path = [v]
                while path[-1]:
                    path.append(parent[path[-1]])
                for route in (path, path[::-1]):
                    direct = launch(route, graph, False)
                    delayed = launch(route, graph, True)
                    check(direct == depth[v] and delayed == direct+1,
                          f"launch {tag} site={v}")
            print(n, name, size, d, out, back, 2*d, direct, delayed)


if __name__ == "__main__":
    parity()
    detectors()
    routes()
    switches()
    print("FAILURES", len(failures))
    raise SystemExit(bool(failures))
