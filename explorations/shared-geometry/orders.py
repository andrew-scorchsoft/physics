"""D197, P25. Check whether order can reduce bias in a volume estimate.
Run with Python 3, NumPy and SciPy. The benchmark is specified in FREEZE.md.
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.spatial.distance import pdist, squareform


def observe(seed, dim):
    """Only labels, split and relations to matches leave the simulator."""
    rng = np.random.default_rng(seed)
    size = rng.poisson(2048)
    x = rng.random((size, dim))
    t = x.mean(axis=1) if dim == 2 else x[:, 0]
    p = 0.5 + 0.34 * np.tanh(6 * (t - 0.5))
    # 1 for A alone, 2 for B alone, 3 for a match
    labels = (rng.random(size) < p).astype(int) + 2 * (rng.random(size) < p)
    visible = rng.permutation(np.flatnonzero(labels))
    x, labels = x[visible], labels[visible]
    coin = rng.random(len(labels)) < 0.5
    for sel in (coin, ~coin):
        anchors = x[(~sel) & (labels == 3)]
        delta = anchors[None, :, :] - x[sel, None, :]
        if dim == 2:
            before = (delta > 0).all(axis=2)
            after = (delta < 0).all(axis=2)
        else:
            ds = abs(delta[:, :, 1:])
            r = np.linalg.norm(np.minimum(ds, 1 - ds), axis=2)
            before = delta[:, :, 0] > r
            after = delta[:, :, 0] < -r
        yield labels[sel], before.astype(np.int8) - after


def reference(labels, rel):
    """Different distance calculation and grouping for the first two halves."""
    n, k = rel.shape
    one_hot = np.eye(3)[rel + 1].reshape(n, 3 * k)
    d = k - one_hot @ one_hot.T
    total = n
    for m in range(2, min(n, 32) + 1):
        left = list(range(n))
        while len(left) >= m:
            root = left[0]
            nearest = sorted(left[1:], key=lambda j: d[root, j])[:m-1]
            group = {root, *nearest}
            left = [j for j in left if j not in group]
            if not any(labels[j] == 3 for j in group):
                a = sum(labels[j] == 1 for j in group)
                total += a * (m - a) / (m - 1)
    return total / 1024


def group_estimate(labels, rel, verify=False):
    n, k = rel.shape
    dist = (np.rint(squareform(pdist(rel, 'hamming')) * k).astype(int)
            if k and n else np.zeros((n, n), int))
    # Stable ties, including other points with exactly the same row.
    ranked = np.argsort(dist, axis=1, kind='stable')
    if verify:
        # Direct count, without SciPy, for each row in this example.
        for i in range(n):
            assert np.array_equal(dist[i], (rel != rel[i]).sum(axis=1))
    total = n
    unordered = n
    for m in range(2, min(n, 32) + 1):
        active = np.ones(n, dtype=bool)
        score = 0
        for _ in range(n // m):
            i = active.argmax()
            group = ranked[i, active[ranked[i]]][:m]
            assert group[0] == i
            active[group] = False
            _, a, b, both = np.bincount(labels[group], minlength=4)
            if not both:
                score += a * b
        total += score / (m - 1)
        # Additional control. With no anchors the permutation breaks all ties.
        blocks = labels[:n // m * m].reshape(-1, m)
        a = (blocks == 1).sum(axis=1)
        b = (blocks == 2).sum(axis=1)
        unordered += (a * b * (a + b == m)).sum() / (m - 1)
    result = np.array([total, unordered]) / 1024
    if verify:
        assert abs(result[0] - reference(labels, rel)) < 1e-12
        assert result[1] == group_estimate(labels, rel[:, :0])[0]
    return result


def trial(args):
    seed, dim = args
    halves = list(observe(seed, dim))
    ordered, unordered = np.mean(
        [group_estimate(labels, rel, seed % 1000 == 0) for labels, rel in halves],
        axis=0)
    all_labels = np.concatenate([labels for labels, _ in halves])
    _, a, b, both = np.bincount(all_labels, minlength=4)
    pooled = (len(all_labels) + a * b / (1 + both)) / 2048
    return ordered, pooled, unordered


def main():
    wins = []
    with ProcessPoolExecutor(max_workers=4) as workers:
        for dim, start in ((2, 197000), (4, 198000)):
            results = list(workers.map(trial, [(start + i, dim) for i in range(40)]))
            errors = np.asarray(results) - 1
            mae = abs(errors).mean(axis=0)
            print(f'd={dim}, seeds {start}–{start + 39}')
            for name, loss, bias in zip(('order', 'pooled', 'no anchors'), mae,
                                        errors.mean(axis=0)):
                print(f'  {name:10} MAE {loss:.12f}  bias {bias:+.12f}')
            print('  individual wins over pooled', sum(abs(errors[:, 0]) < abs(errors[:, 1])))
            wins.append(mae[0] < mae[1])
    print('P25', 'PASS' if all(wins) else 'FAIL')


if __name__ == '__main__':
    main()
