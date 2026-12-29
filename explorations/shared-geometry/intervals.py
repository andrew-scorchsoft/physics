"""D197. Small reference implementation for DIAMONDS.md (Python, NumPy, SciPy).

Run this file for deterministic arithmetic checks. The dense all-pairs fit
is for inspecting the construction, not for large catalogues.
"""
from math import ceil, log

import numpy as np
from scipy.optimize import linprog


def numerator(marks, profiles):
    """One split direction, targets already in random priority order."""
    n = len(marks)
    # Hamming counts rank like fractions, including ties with zero anchors.
    distances = [np.count_nonzero(profiles != row, axis=1) for row in profiles]
    total = float(n)
    for m in range(2, n + 1):
        remaining = list(range(n))
        while len(remaining) >= m:
            root = remaining[0]
            # Stable sorting includes root first, even with identical rows.
            group = sorted(remaining, key=distances[root].__getitem__)[:m]
            remaining = [j for j in remaining if j not in group]
            _, a, b, _ = np.bincount(marks[group], minlength=4)
            if a + b == m:
                total += a * b / (m - 1)
    return total


def calibrate(inside, estimates, rho, a):
    """Minimise the largest scaled absolute residual, including the total."""
    # Work in counts for numerical scaling. The last variable is the maximum.
    y = rho * np.asarray(estimates)
    ell = log(2 + rho)
    scale = np.sqrt(ell * y) + ell
    matrix = np.asarray(inside, float)
    m = matrix.shape[1]
    constraints = np.vstack((np.c_[matrix, -scale], np.c_[-matrix, -scale]))
    fit = linprog(np.r_[np.zeros(m), 1], constraints, np.r_[y, -y],
                  bounds=[(1, a**-2)] * m + [(0, None)], method='highs-ds')
    if not fit.success:
        raise RuntimeError(fit.message)
    return fit.x[:-1], fit.fun


def estimate(marks, rel, rho, a, *, seed=None, k=None):
    """Supply 1 for A alone, 2 for B alone, 3 for a match. Each column
    of rel refers to a match, in input order. Entry +1 means row before
    column, -1 means after, 0 means neither (including self).

    Return raw and additive volumes keyed by forward matched row pairs
    (None for the total, omitted pairs have zero volume), weights z in
    match order and the LP objective. Supply a fresh seed for a new draw.
    """
    marks, rel = np.asarray(marks), np.asarray(rel)
    matched = np.flatnonzero(marks == 3)
    n = len(marks)
    if rel.shape != (n, len(matched)) or not np.isin(rel, [-1, 0, 1]).all():
        raise ValueError('Expected one ternary column per matched event')
    if not np.isin(marks, [1, 2, 3]).all() or not (0 < a <= 1 and rho > 0):
        raise ValueError('Invalid marks, coverage or intensity')
    marks = marks.astype(int)
    if k is None:
        k = ceil(64 * log(2 + rho))
    if not 1 <= k <= rho:
        raise ValueError('Need 1 <= k <= rho so each colour has intensity at least one')
    r = rho / k
    cap = ceil(r**0.25 * log(2 + r))
    rng = np.random.default_rng(seed)
    colour = rng.integers(k, size=n)
    side = rng.integers(2, size=n)
    priority = rng.permutation(n)
    anchors = rng.permutation(len(matched))

    def rows():
        yield None, np.ones(n, bool), anchors
        for i, j in np.argwhere(rel[matched] == 1):
            mask = (rel[:, i] == -1) & (rel[:, j] == 1)
            # Remove tips before capping. All other matches remain eligible,
            # including those outside the interval.
            yield (matched[i], matched[j]), mask, anchors[(anchors != i) & (anchors != j)]

    raw, inside = {}, []
    for key, mask, eligible in rows():
        inside.append(mask[matched])
        values = np.zeros(k)
        for c in range(k):
            for s in (0, 1):
                targets = priority[(mask & (colour == c) & (side == s))[priority]]
                ids = matched[eligible]
                cols = eligible[(colour[ids] == c) & (side[ids] != s)][:cap]
                # Average the two directions, each normalised by 2/r.
                values[c] += numerator(marks[targets], rel[np.ix_(targets, cols)]) / r
        raw[key] = float(np.median(values))
    z, objective = calibrate(inside, list(raw.values()), rho, a)
    fitted = dict(zip(raw, np.asarray(inside) @ z / rho))
    return raw, fitted, z, objective


def witnessed(rel):
    """Strict matched intermediates certify even cross-list comparisons."""
    rel = np.asarray(rel)
    return (rel == 1) @ (rel == -1).T


def check():
    # Toy k=1 or 3 keeps groups populated. These are checks of arithmetic,
    # not tests of the large-intensity guarantee with k=ceil(64 log(2+rho)).
    # Here both tips lead the anchor priority list and the cap is two.
    # Deleting them first admits event 6, outside (0,5). It pairs 1 with 3
    # and 2 with 4. Sizes 2,3,4 contribute 2,1,4/3. With no usable anchor
    # the permutation starts 3,4,1,2 and the size-two contribution vanishes.
    marks = [3, 1, 1, 2, 2, 3, 3]
    rel = np.array([[0, 1, 1], [-1, 1, 1], [-1, 1, 0], [-1, 1, 1],
                    [-1, 1, 0], [-1, 0, 0], [-1, 0, 0]])
    for expected in (25/3, 19/3):
        raw, *_ = estimate(marks, rel, 1, 0.5, seed=198, k=1)
        np.testing.assert_allclose(raw[0, 5], expected)
        rel[1:5, 2] = 0

    chain = [[0, 1, 1], [-1, 1, 1], [-1, 0, 1], [-1, -1, 1], [-1, -1, 0]]
    raw, fitted, z, score = estimate([3, 1, 3, 2, 3], chain, 8, 0.5, seed=1, k=1)
    # The two singletons pair up, giving one extra count. Neither adjacent
    # interval contains a match, so their residual is an unavoidable floor.
    assert raw == {None: 6/8, (0, 2): 1/8, (0, 4): 4/8, (2, 4): 1/8}
    assert (z >= 1).all() and (z <= 4).all()
    np.testing.assert_allclose([fitted[None], fitted[0, 4], fitted[0, 2], fitted[2, 4]],
                               [z.sum()/8, z[1]/8, 0, 0])
    np.testing.assert_allclose(score, 1 / (log(10) + np.sqrt(log(10))))
    witness = witnessed(chain)
    assert witness[1, 3] and not witness[3, 1] and not witness[0, 1]

    # Independent LP solution. Both target counts are 3. Two outer weights
    # cost at least 2, forcing a worst miss >= 1, attained by (1, 2, 1).
    z, score = calibrate([[1, 1, 1], [0, 1, 0]], [3/8, 3/8], 8, 0.5)
    np.testing.assert_allclose(z, [1, 2, 1])
    np.testing.assert_allclose(score, 1 / (log(10) + np.sqrt(3 * log(10))))

    # No matches. The total is still estimated, but the fitted measure is empty.
    raw, fitted, z, score = estimate([1, 2], np.empty((2, 0)), 8, 0.5, seed=0, k=1)
    assert raw == {None: 3/8} and fitted == {None: 0} and not z.size
    np.testing.assert_allclose(score, 3 / (log(10) + np.sqrt(3 * log(10))))
    # Three colours with counts 2, 2, 1, and perfect capture fixes z to one.
    raw, fitted, z, _ = estimate([3]*5, np.zeros((5, 5)), 9, 1, seed=0, k=3)
    assert raw == {None: 2/3} and fitted == {None: 5/9}
    print('Matched intervals, witnesses, median and positive fit passed.')


if __name__ == '__main__':
    check()
