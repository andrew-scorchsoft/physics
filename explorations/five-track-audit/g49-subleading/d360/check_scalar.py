"""Exact forward scalar-tree computation, independent of the supertree recursion.

Each momentum is a tuple of labels, hence a sum of outgoing momenta.
The polynomial ring uses nine independent mass-squared invariants.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from functools import lru_cache

from sympy.polys.rings import ring
from sympy import QQ

R, s, t, x0, x1, x2, y0, y1, y2, z = ring(
    's,t,x0,x1,x2,y0,y1,y2,z', QQ)
u = -s-t
x = [x0, x1, x2, -x0-x1-x2]
y = [y0, y1, y2, -y0-y1-y2]
zero = R.zero
gram = [[zero, s, t, u], [s, zero, u, t],
        [t, u, zero, s], [u, t, s, zero]]
for i, row in enumerate(gram):
    row.extend([x[i], -x[i], y[i], -y[i]])
for i in range(4):
    gram.append([row[4+i] for row in gram[:4]] +
                [[zero, zero, z, -z], [zero, zero, -z, z],
                 [z, -z, zero, zero], [-z, z, zero, zero]][i])
assert all(sum(row, zero) == 0 for row in gram)


@lru_cache(None)
def dot(a, b):
    """Twice the inner product, including off-shell legs."""
    return sum((gram[i][j] for i in a for j in b), zero)


def remove(a, b):
    return tuple(i for i in a if i not in b)


def pairs(v):
    """Three pairings."""
    return sum((dot(v[0], j)*dot(*remove(v, (v[0], j)))
                for j in v[1:]), zero)


def vertex(p, q):
    """Labelled scalar vertices with external momenta outgoing."""
    n = len(p)
    assert len(q) == n
    if n == 2:
        return dot(*p)*dot(*q)
    if n == 3:
        return sum((dot(i,j)*dot(*remove(p, (i,)))*dot(*remove(q, (j,)))
                    for i in p for j in q), zero)
    assert n == 4
    return 4*pairs(p)*pairs(q) + 2*sum((
        dot(i,r)*dot(j,w)*dot(*remove(p, (i,j)))*dot(*remove(q, (r,w)))
        for i,j in combinations(p, 2) for r,w in permutations(q, 2)), zero)


def central(*ends):
    """Insert the (positive) outgoing sums at the central vertex."""
    rem = remove(range(8), sum(ends, ()))
    p = tuple((i,) for i in rem if i < 4)
    q = tuple((i,) for i in rem if i >= 4)
    for a in ends:
        if sum(i < 4 for i in a) == 2:
            p += (a,)
        else:
            q += (a,)
    return vertex(p, q)


def end(a):
    """Only the end's internal leg carries the *negative* sum."""
    p = tuple((i,) for i in a if i < 4)
    q = tuple((i,) for i in a if i >= 4)
    if len(p) == 2:
        q += (a,)
    else:
        p += (a,)
    return -vertex(p, q)


def pole(a):
    return sum((gram[i][j] for i,j in combinations(a, 2)), zero)


def h(a, b):
    """Quadratic-graph numerators for *unordered* disjoint ends."""
    p = tuple(i for i in a if i < 4)
    q = tuple(i for i in b if i < 4)
    if len(q) > len(p):
        return h(b, a)
    if len(p) == 1:
        return z**2*gram[p[0]][q[0]]**2
    v = gram[p[0]][p[1]]
    leg = a[-1]
    if len(q) == 1:
        return v**2*gram[leg][q[0]]**2
    if leg//2 == b[-1]//2:
        return zero
    return v**4


def divide_two(f, a, b):
    """Write f = a*q + b*r; triangularise the linear divisors first."""
    k = a.ring.domain.zero
    if a.LM == b.LM:
        k = b.LC/a.LC
        b = b - k*a
    assert b and a.LM != b.LM
    (q, r), rem = f.div([a, b])
    assert not rem and f == a*q+b*r
    return q-k*r, r


def main():
    ends = [a for a in combinations(range(8), 3)
            if 0 < sum(i < 4 for i in a) < 3 and pole(a)]
    assert len(ends) == 40
    single = defaultdict(lambda: zero)
    count = Counter()
    for a in ends:
        single[pole(a)] += end(a)*central(a)
    for a,b in combinations(ends, 2):
        if set(a).intersection(b):
            continue
        v = end(a)*end(b)*central(a,b)
        w = z**2*h(a,b)
        if not w:
            assert not v
            count['vanishing'] += 1
            continue
        count['two poles'] += 1
        qa, qb = divide_two(v-w, pole(a), pole(b))
        single[pole(b)] += qa
        single[pole(a)] += qb
    print('Regular ends:', len(ends), 'distinct poles:', len(single), dict(count))
    local = central()
    assert local
    total = local
    for d, f in single.items():
        q, rem = f.div(d)
        assert not rem and f == d*q
        total += q
    print('Scalar tree minus z^2 H:', total)
    assert total == -8*z**2*(s**2+t**2+u**2)
    print('Dropping the octic vertex changes the answer by', len(local), 'monomials.')
    print('Checked all double and single residues and the polynomial remainder over QQ.')


if __name__ == '__main__':
    main()
