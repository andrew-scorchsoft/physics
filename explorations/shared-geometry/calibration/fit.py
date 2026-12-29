"""D200. Fit one measure before choosing any test diamonds (WINDOWS.md).

This lets a curvature calculation use a single induced order of retained
matches. Run this file with Python 3 and NumPy for deterministic checks on
hand-built orders. No sampling of spacetime or test windows is involved.
"""
from math import ceil, isfinite, log

import numpy as np


def _distance(rows, centre):
    if rows.shape[1] == 0:
        return np.zeros(len(rows))
    return np.mean(rows != centre, axis=1)


def _tree(rows):
    """Prim's tree rooted at 0. Input rows already have random priority."""
    size, anchors = rows.shape
    children = [[] for _ in rows]
    if size < 2:
        return children
    root_m = np.sqrt(np.mean(rows != 0, axis=1)) if anchors else np.zeros(size)
    best = np.full(size, np.inf)
    parent = np.full(size, -1)
    node = 0
    for _ in range(size - 1):
        # The edge appears when r(r + s) = d. Rationalise the positive
        # root. Identical rows have zero cost even if both are all zeros.
        d = _distance(rows, rows[node])
        s = root_m + root_m[node]
        r = np.divide(2*d, s + np.sqrt(s*s + 4*d), out=np.zeros(size), where=d > 0)
        best[node] = -1  # in the tree
        improve = r < best
        best[improve], parent[improve] = r[improve], node
        node = np.argmin(np.where(best >= 0, best, np.inf))
        children[parent[node]].append(node)
    # The largest chosen edge gives the first connected threshold.
    return children


def _traversal(children):
    """Write on entry at even depth and on exit at odd depth."""
    stack = [(0, True, False)] if children else []
    while stack:
        node, even, exiting = stack.pop()
        if even or exiting:
            yield node
        if not exiting:
            if not even:
                stack.append((node, even, True))
            stack.extend((child, not even, False) for child in reversed(children[node]))


def _pilot(rows, matched, centre, bandwidth, a0):
    near = _distance(rows, centre) <= bandwidth
    return max(a0, matched[near].mean()) if near.any() else 1.0


def _factor(lot, exclusive, c):
    if lot[0] != exclusive:
        return 1.0
    n = len(lot) - 1
    m = np.count_nonzero(lot[1:] == 3)
    return 1 + 3/c - 3*m/(n*c**2) + m*(m-1)/(n*(n-1)*c**3)


def fit(labels, relations, rho, a0, seed):
    """Return (weights in units of 1/rho, retained mask, nominal density).

    Supply one row per visible event in arbitrary order. Labels 1, 2, 3
    mean A alone, B alone, both. Columns correspond ONLY to matches, in
    input order. Entries are -1, 0, +1 for earlier, unrelated (or self),
    later. Assume exact induced comparisons and matching. The caller
    supplies intensity rho and a lower bound a0 on *joint* capture.

    Both arrays returned have visible length. Unmatched rows have zero
    weight and cannot be retained. For the subset use unit counts divided
    by the returned density. Restrict the original order to kept rows.
    """
    rho, a0 = float(rho), float(a0)
    if not (isfinite(rho) and rho > 0 and 0 < a0 <= 1):
        raise ValueError('require finite rho > 0 and joint floor 0 < a0 <= 1')
    labels, relations = np.asarray(labels), np.asarray(relations)
    if labels.ndim != 1 or not np.isin(labels, [1, 2, 3]).all():
        raise ValueError('expected a vector of visible marks 1, 2, 3')
    matched = labels == 3
    if (relations.shape != (len(labels), matched.sum())
            or not np.isin(relations, [-1, 0, 1]).all()):
        raise ValueError('expected ternary comparisons from visible rows to matches')

    inv = 1/a0
    root_cap = 1 + 3*inv + inv*inv*inv
    cap = root_cap * root_cap
    if rho/cap == 0:
        raise ValueError('nominal density too small for floating point')
    n = 1 + ceil(3/a0)
    k = 2*(n + 1) + 1
    bandwidth = (log(2 + rho)/rho)**(1/6)
    # Keep the tree priorities independent of how many permutations
    # were needed in other rotations.
    colours, priorities, lots, coins = map(
        np.random.default_rng, np.random.SeedSequence(seed).spawn(4))
    colour = colours.integers(3, size=len(labels))
    weights = matched.astype(float)  # includes leftovers
    for t in range(3):
        targets = priorities.permutation(np.flatnonzero(colour == t))
        if len(targets) < k:
            continue
        pilots = np.flatnonzero(colour == (t + 1) % 3)
        anchors = np.flatnonzero(colour[matched] == (t + 2) % 3)
        rows = relations[np.ix_(targets, anchors)]
        pilot_rows = relations[np.ix_(pilots, anchors)]
        order = list(_traversal(_tree(rows)))
        for start in range(0, len(order) - k + 1, k):
            block = order[start:start+k]
            c = _pilot(pilot_rows, matched[pilots], rows[block[0]], bandwidth, a0)
            group = targets[block]
            for i in group[matched[group]]:
                others = lots.permutation(labels[group[group != i]])
                weights[i] = (_factor(others[:n+1], 1, c)
                              * _factor(others[n+1:], 2, c))
    retained = coins.random(len(labels)) < weights / cap
    return weights, retained, rho / cap


def check():
    # On this branching tree the jump from 1 to 5 needs all three edges.
    tree = [[1, 2], [3, 4], [5], [], [], []]
    assert list(_traversal(tree)) == [0, 3, 4, 1, 5, 2]
    assert list(_traversal([])) == []
    assert _tree(np.zeros((4, 0))) == [[1, 2, 3], [], [], []]

    # A chain with duplicated rows. Verify the bottleneck directly by
    # comparing against the least edge crossing each cut of the tree.
    rows = np.array([[-1, -1], [1, 1], [1, -1], [1, -1], [0, -1]])
    tree = _tree(rows)
    assert sorted(_traversal(tree)) == list(range(len(rows)))

    def radius(i, j):
        s = sum((np.count_nonzero(rows[x])/2)**0.5 for x in (i, j))
        d = np.count_nonzero(rows[i] != rows[j])/2
        return ((s*s + 4*d)**0.5 - s)/2

    for parent, children in enumerate(tree):
        for child in children:
            side = [child]
            for vertex in side:
                side.extend(tree[vertex])
            other = set(range(len(rows))) - set(side)
            assert np.isclose(radius(parent, child),
                              min(radius(i, j) for i in side for j in other))

    marks = np.array([False, False, True, False, True])
    assert _pilot(rows, marks, rows[0], 0, 0.25) == 0.25
    assert _pilot(rows, marks, rows[2], 0, 0.25) == 0.5
    assert _pilot(rows[:0], marks[:0], rows[0], 1, 0.25) == 1
    assert _pilot(rows[:, :0], marks, [], 0, 0.25) == 0.4
    lot = np.array([1, 3, 3, 3, 1, 2, 2, 2])
    assert np.isclose(_factor(lot, 1, 0.5), 1 + 6 - 36/7 + 48/42)
    assert _factor(lot, 2, 0.5) == 1

    # A totally ordered visible list. No comparison between exclusive
    # records exists in the input. Reversal preserves row disagreements.
    labels = np.tile([3, 1, 3, 2], 48)
    indices = np.arange(len(labels))
    rel = np.sign(indices[:, None] - indices[labels == 3])
    weights, keep, density = fit(labels, rel, 625, 0.5, 200)
    assert density == 625/225
    assert np.all(weights[labels != 3] == 0) and not keep[labels != 3].any()
    assert np.all(weights[labels == 3] >= 1) and np.max(weights) <= 225
    assert np.any(weights > 1)
    coins = np.random.default_rng(np.random.SeedSequence(200).spawn(4)[3])
    assert np.array_equal(keep, coins.random(len(labels)) < weights/225)
    for matrix in (rel, -rel):
        w, mask, _ = fit(labels, matrix, 625, 0.5, 200)
        assert np.array_equal(w, weights) and np.array_equal(mask, keep)
    for labels in ([], [1, 2, 3], [1, 2]*60, [3]*80):
        rel = np.zeros((len(labels), labels.count(3)), dtype=int)
        w, mask, _ = fit(labels, rel, 625, 0.5, 200)
        assert np.array_equal(w, np.asarray(labels) == 3)
        assert not np.any(mask & (w == 0))
    print('D200 tree, pilot, lot, support, reversal and empty-input checks passed.')


if __name__ == '__main__':
    check()
