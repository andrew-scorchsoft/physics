"""Exact integer branching for spinors. A character is {weight tuple: multiplicity}.

Weights are stored doubled (or scaled) so that everything is an integer.
Coordinates: (a, b, k...) where a and b are twice the spins under the two
halves of the complexified Lorentz algebra and k... are weights of K.
"""
from collections import Counter
from itertools import combinations


def neg(w):
    return tuple(-x for x in w)


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def mul(f, g):
    out = Counter()
    for u, m in f.items():
        for v, n in g.items():
            out[add(u, v)] += m * n
    return Counter({w: m for w, m in out.items() if m})


def plus(f, g, s=1):
    out = Counter(f)
    for w, m in g.items():
        out[w] += s * m
    return Counter({w: m for w, m in out.items() if m})


def dual(f):
    return Counter({neg(w): m for w, m in f.items()})


def half_set(V):
    """Pick one weight from each +/- pair of the vector representation."""
    zero = tuple([0] * len(next(iter(V))))
    out = []
    for w, m in V.items():
        if w > zero:
            assert V[neg(w)] == m, "vector rep must be self-dual"
            out += [w] * m
    z = V.get(zero, 0)
    assert z % 2 == 0
    return out + [zero] * (z // 2)


def half_spinors(V):
    """S+ and S-, straight from the sign-choice definition. Weights come out doubled."""
    dim = len(next(iter(V)))
    even, odd = Counter({tuple([0] * dim): 1}), Counter()
    for w in half_set(V):
        m = neg(w)
        e, o = Counter(), Counter()
        for u, c in even.items():
            e[add(u, w)] += c
            o[add(u, m)] += c
        for u, c in odd.items():
            o[add(u, w)] += c
            e[add(u, m)] += c
        even, odd = e, o
    return even, odd


# ---- characters of small groups -------------------------------------------
def su2(d):
    return Counter({(k,): 1 for k in range(-(d - 1), d, 2)})


def su5():
    """SU(5) weights in Z^5 modulo (1,1,1,1,1), stored as (5x - sum x) to be canonical."""
    def c(x):
        s = sum(x)
        return tuple(5 * t - s for t in x)
    e = [tuple(int(i == j) for j in range(5)) for i in range(5)]
    five = Counter(c(v) for v in e)
    ten = Counter(c(add(u, v)) for u, v in combinations(e, 2))
    fifteen = Counter(ten)
    fifteen.update(c(add(v, v)) for v in e)
    adj = mul(five, dual(five))
    adj[tuple([0] * 5)] -= 1
    return {"1": Counter({tuple([0] * 5): 1}), "5": five, "10": ten, "15": fifteen, "24": adj}


def tensor(f, g):
    """External product: weights concatenated."""
    return Counter({u + v: m * n for u, m in f.items() for v, n in g.items()})


def so10():
    e = [tuple(2 * int(i == j) for j in range(5)) for i in range(5)]
    V = Counter(e + [neg(x) for x in e])
    p, m = half_spinors(Counter({tuple(t // 2 for t in w): c for w, c in V.items()}))
    return {"1": Counter({tuple([0] * 5): 1}), "10": V, "16": p}


def lorentz_split(D):
    """Split a virtual character by Lorentz irreducible. D uses coordinates (a, b, ...),
    a, b being twice the spin. Returns {(2jL, 2jR): K-character}."""
    layers = {}
    rest = Counter(D)
    while rest:
        a, b = max((w[0], w[1]) for w in rest)
        # highest a, then highest b at that a: a genuine top layer
        top = Counter({w[2:]: m for w, m in rest.items() if w[:2] == (a, b)})
        layers[(a, b)] = top
        for i in range(-a, a + 1, 2):
            for j in range(-b, b + 1, 2):
                for k, m in top.items():
                    rest[(i, j) + k] -= m
        rest = Counter({w: m for w, m in rest.items() if m})
    return layers


def multiple(f, g):
    """Return N with f = N g, or None."""
    if not f:
        return 0
    w = next(iter(g))
    if f.get(w, 0) % g[w]:
        return None
    N = f.get(w, 0) // g[w]
    return N if N and f == Counter({k: N * m for k, m in g.items()}) else None
