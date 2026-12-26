"""Exact characters as integer Laurent polynomials.  Standard library only.

A weight is a tuple (a, b, c1, c2, w, y):
  a, b    twice the third spin component of the two halves of the Lorentz algebra
  c1, c2  colour weight in the Dynkin basis
  w       twice the third component of weak isospin
  y       hypercharge in units of 1/6
A character is a dict {weight: multiplicity}.
"""
from collections import Counter
from fractions import Fraction
from itertools import product

ZERO = (0,) * 6


def add(*xs):
    out = Counter()
    for x in xs:
        for k, v in x.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def scale(n, x):
    return {k: n * v for k, v in x.items()} if n else {}


def sub(x, y):
    return add(x, scale(-1, y))


def mul(x, y):
    out = Counter()
    for k, v in x.items():
        for l, u in y.items():
            out[tuple(map(int.__add__, k, l))] += v * u
    return {k: v for k, v in out.items() if v}


def adams(x):
    """Second Adams operation: every weight doubled."""
    return {tuple(2 * i for i in k): v for k, v in x.items()}


def half(x):
    assert all(v % 2 == 0 for v in x.values())
    return {k: v // 2 for k, v in x.items()}


def alt2(x):
    return half(sub(mul(x, x), adams(x)))


def sym2(x):
    return half(add(mul(x, x), adams(x)))


def dual(x):
    return {tuple(-i for i in k): v for k, v in x.items()}


def conj(x):
    """Complex conjugate as a representation of real SL(2,C) x compact K."""
    return {(k[1], k[0]) + tuple(-i for i in k[2:]): v for k, v in x.items()}


def dim(x):
    return sum(x.values())


ONE = {ZERO: 1}
C3 = [(1, 0), (-1, 1), (0, -1)]
COL = {'1': [(0, 0)], '3': C3, '3b': [(-p, -q) for p, q in C3]}


def irr(ja, jb, colour, weak, y):
    """Irreducible piece: dimensions ja, jb, weak; colour '1', '3' or '3b'."""
    st = lambda d: range(-(d - 1), d, 2)
    return {(a, b, c[0], c[1], w, y): 1
            for a in st(ja) for b in st(jb) for c in COL[colour] for w in st(weak)}


def k(colour, weak, y):
    return irr(1, 1, colour, weak, y)


LA, LB = irr(2, 1, '1', 1, 0), irr(1, 2, '1', 1, 0)
FAMILY = add(k('3', 2, 1), k('3b', 1, -4), k('3b', 1, 2), k('1', 2, -3), k('1', 1, 6))
E = sub(FAMILY, dual(FAMILY))               # the unpaired part of one family
CLEAN = mul(sub(LA, LB), E)                 # what one clean family looks like in D


def excess(matter):
    """matter is the complexified character of all fields and their conjugates."""
    return sub(matter, dual(matter))


def families(matter):
    """N if the excess is N clean families and nothing else, otherwise None."""
    d = excess(matter)
    if not d:
        return 0
    key = next(iter(CLEAN))
    n, r = divmod(d.get(key, 0), CLEAN[key])
    return n if r == 0 and d == scale(n, CLEAN) else None


def real(x):
    """A complex field together with its conjugate."""
    return add(x, conj(x))


def spinors(vector):
    """The two half-spinors, from one weight of each +/- pair of the vector."""
    todo, pos = Counter(vector), []
    for wt in sorted(vector):
        neg = tuple(-i for i in wt)
        while todo[wt] > 0:
            pos.append(wt)
            todo[wt] -= 1
            todo[neg] -= 1
    assert not any(todo.values()), 'a zero weight, or not self-dual'
    s = [{ZERO: 1}, {}]                     # doubled weights, halved at the end
    for p in pos:
        up, dn = {p: 1}, {tuple(-i for i in p): 1}
        s = [add(mul(s[0], up), mul(s[1], dn)), add(mul(s[0], dn), mul(s[1], up))]
    out = []
    for x in s:
        assert all(i % 2 == 0 for w in x for i in w)
        out.append({tuple(i // 2 for i in w): v for w, v in x.items()})
    return out
