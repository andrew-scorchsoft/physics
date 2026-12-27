"""G31 on an already marked order below a slice. No coordinates or density.

future[i] is the FULL strict future of i within the sample, as a set of
indices. Caller supplies a valid transitive order, a future-set far label
and complete caps as in geometry.md. The code does not infer these inputs.
Run the file to check against exhaustive thinning on a small order.
"""
from itertools import product
from math import fsum, gamma, isclose, log1p, exp, pi, sqrt

PLUS = (-325/77, 0, 1800/11)
MINUS = (-7180/231, 40, 3000/11)
C = gamma(.75)/(4*(pi/3)**.75)
DA = sqrt(3)/10


def scores(future, far, k):
    """Conditional H1, H2, M2 at retention 1/k in linear time in order size."""
    if k < 1 or int(k) != k:
        raise ValueError("positive integer k required")
    p = 1/k
    nf = [len(row & far) for row in future]

    def weight(n, j):
        if n < j:
            return 0.0
        if k == 1:
            return float(n == j)
        return p**(j+1)*exp((n-j)*log1p(-p))

    def contributions():
        for i, row in enumerate(future):
            if i in far or not nf[i]:
                continue
            n, a = len(row), nf[i]
            # A near successor's far successors already belong to this cap.
            pairs = sum(nf[j] for j in row if j not in far)
            w = weight(n, 2)
            yield (a*weight(n, 1), (a*(a-1)//2)*w, pairs*w)

    return tuple(map(fsum, zip(*contributions()))) or (0., 0., 0.)


def estimate(future, far):
    """Return E+/V^(1/4), E-/V^(1/4), A/sqrt(V), spherical 2m/r estimates."""
    n = len(future)
    if not n:
        return 0., 0., 0., 0.
    k = 1 << ((n.bit_length()-1)//3)
    first = scores(future, far, k)
    second = scores(future, far, 16*k)
    contrast = [4*v-u for u, v in zip(first, second)]
    s = (k/n)**.25

    def component(b):
        return s*fsum(x*y for x, y in zip(contrast, b))/C

    plus, minus = component(PLUS), component(MINUS)
    area = s*s*first[0]/DA
    return plus, minus, area, (1+plus*minus/(16*pi*area) if area else 0.)


def exhaustive(future, far, k):
    """Actually discard every possible subset and count the patterns."""
    p, n = 1/k, len(future)
    out = [0., 0., 0.]
    for flags in product((False, True), repeat=n):
        keep = {i for i, x in enumerate(flags) if x}
        prob = p**len(keep)*(1-p)**(n-len(keep))
        for i in keep - far:
            cap = keep & future[i]
            if cap <= far and len(cap) in (1, 2):
                out[len(cap)-1] += prob
            if len(cap) == 2 and len(cap & far) == 1:
                j, = cap - far
                if cap & far <= future[j]:
                    out[2] += prob
    return out


if __name__ == '__main__':
    from random import Random
    rng = Random(97)
    # Closed and open mixed triples have the same side labels.
    assert scores([{1, 2}, {2}, set()], {2}, 1) == (1, 0, 1)
    assert scores([{1, 2}, set(), set()], {2}, 1) == (0, 0, 0)
    for trial in range(40):
        order = [set() for _ in range(8)]
        for i in reversed(range(8)):
            for j in range(i+1, 8):
                if rng.random() < .36:
                    order[i] |= {j} | order[j]
        far = set(range(rng.randrange(1, 8), 8))
        for k in (1, 2, 3, 16, 32):
            a, b = scores(order, far, k), exhaustive(order, far, k)
            assert all(isclose(x, y, rel_tol=1e-12) for x, y in zip(a, b))
        x, y, area, compactness = estimate(order, far)
        if area:
            assert isclose((compactness-1)*16*pi*area, x*y, abs_tol=1e-10)
    print("200 exhaustive thinning comparisons and two labelled triples passed")
