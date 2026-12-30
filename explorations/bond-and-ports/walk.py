"""D277 and P68. Integer walk moments and rigorous real-time remainder.
Run with Python 3.12 (only the standard library). Do not disable asserts.
"""
from fractions import Fraction
from math import factorial

A, B = 4, 5
U, T, ORDER = 4, 5, 248


def graph(right, length, relabel=False, leaves=False):
    """The neighbours of a vertex are stored separately from port names."""
    edges = [(0, 1), (2, 3), (7, 8)]
    for j, pair in enumerate(('03', '03', '02', '01', '12', '01'), 4):
        edges.extend((i, j) for i in range(4) if (str(i) in pair) != right)
    if length:
        edges.append((A, 10))
        edges.extend((i, i + 1) for i in range(10, length + 9))
    n = 10 + length
    if leaves:
        edges.extend([(A, n), (A, n + 1)])
        n += 2
    out = [set() for _ in range(n)]
    perm = list(range(n))
    if relabel:
        perm[0], perm[6] = 6, 0
    for x, y in edges:
        i, j = perm[x], perm[y]
        assert i != j and i not in out[j]
        out[i].add(j)
        out[j].add(i)
    seen = {A}
    for _ in range(n):
        seen |= set().union(*(out[j] for j in seen))
    assert len(seen) == n
    return out


def det(rows):
    """Fraction-free elimination with row pivoting."""
    a = [list(r) for r in rows]
    n = len(a)
    sign = prev = 1
    for i in range(n - 1):
        j = next(j for j in range(i, n) if a[j][i])
        if j != i:
            a[i], a[j] = a[j], a[i]
            sign *= -1
        for row in a[i + 1:]:
            for k in range(i + 1, n):
                row[k], r = divmod(row[k] * a[i][i] - row[i] * a[i][k], prev)
                assert r == 0
        prev = a[i][i]
    return sign * a[-1][-1]


def minor(right):
    g = graph(right, 0)
    ids = sorted(set(range(10)) - {A})
    v = [int(i == B) for i in range(10)]
    rows = []
    for _ in ids:
        rows.append([v[i] for i in ids])
        v = [sum(v[j] for j in adj) if i != A else 0 for i, adj in enumerate(g)]
    return det(rows)


def check_switch(left, right):
    """Check 2 S M_left = M_right 2 S entrywise. S fixes both ports."""
    n = len(left)

    def twice(i, j):
        return int(i < 4 and j < 4) + (-2 if i < 4 else 2) * (i == j)

    for i in range(n):
        for j in range(n):
            assert sum(twice(i, k) for k in left[j]) == sum(twice(k, j) for k in right[i])
    assert max(map(len, left)) == 6 and max(map(len, right)) == 5


def moments(g, u, order=ORDER):
    """For each k split H^k at the middle, using symmetry of H."""
    n = len(g)
    moves = [[x * n + j for x in g[i]] + [i * n + y for y in g[j]]
             for i in range(n) for j in range(n)]

    def advance(v):
        w = [0] * (n * n)
        for i, value in enumerate(v):
            if value:
                if i % (n + 1) == 0:
                    w[i] += u * value
                for j in moves[i]:
                    w[j] -= value
        return w

    def dot(v, w):
        return sum(x * y for x, y in zip(v, w) if x and y)

    v, w = [0] * (n * n), [0] * (n * n)
    v[A * (n + 1)] = w[B * (n + 1)] = 1
    values = [dot(v, w)]
    for _ in range(order // 2):
        v = advance(v)
        values.append(dot(v, w))
        w = advance(w)
        values.append(dot(v, w))
    assert len(values) == order + 1
    return values


def probability(values, t=T):
    """Exact squared modulus of the Taylor polynomial."""
    x = y = 0
    for j in reversed(range(len(values))):
        x, y = values[j] + Fraction(t, j + 1) * y, -Fraction(t, j + 1) * x
    return x*x + y*y


def run():
    assert (minor(False), minor(True)) == (-4, 4)
    delta = Fraction((T * (2*6 + U))**(ORDER + 1), factorial(ORDER + 1))
    err = 2*delta + delta**2
    print('amplitude, probability error caps', float(delta), float(err))
    for length in (24, 124):
        left, right = graph(False, length), graph(True, length)
        check_switch(left, right)
        dark = graph(False, length, leaves=True)
        assert dark[-1] == dark[-2] == {A}
        assert moments(left, 0) == moments(right, 0)
        ml, mr = moments(left, U), moments(right, U)
        assert ml == moments(graph(False, length, relabel=True), U)
        pl, pr = probability(ml), probability(mr)
        bound = abs(pl - pr) - 2*err
        print('L, left, right, gap floor', length, float(pl), float(pr), float(bound))
        assert bound > Fraction(5, 1000)
        assert pl - pr - 2*err > Fraction(997, 10000)
    print('P68 exact checks passed (also compare independent floating replay)')


if __name__ == '__main__':
    run()
