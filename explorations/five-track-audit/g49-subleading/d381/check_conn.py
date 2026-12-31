"""Exact checks for CONN.md. Python 3.10+ standard library only.

Grassmann variables in each block are spin-major, then flavour-major.
The second test enumerates all labelled assignments BEFORE the logarithm.
It uses rational arithmetic and retains each power of c and the first
phase derivative separately. It does not test the analytic limit.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import factorial, prod


def sign(order):
    return (-1) ** sum(x > y for j, x in enumerate(order) for y in order[j+1:])


def det4(d):
    return sum(sign(p) * prod(d[i][j] for i, j in enumerate(p))
               for p in permutations(range(4)))


def exterior_multiply(p, q):
    """Bitset exterior multiplication. Keep products in increasing order."""
    out = defaultdict(int)
    for a, v in p.items():
        for b, w in q.items():
            if a & b:
                continue
            inversions = 0
            bits = b
            while bits:
                low = bits & -bits
                inversions += (a // low).bit_count()
                bits -= low
            out[a | b] += (-1 if inversions % 2 else 1) * v * w
    return {m: x for m, x in out.items() if x}


def wave(block, spin):
    f = {0: 1}
    for a in range(4):
        f = exterior_multiply(f, {1 << (8*block + 4*i + a): spin[i] for i in range(2)})
    return f


def odd_integral(d, kernel, waves):
    """Top coefficient with exp(-u^T (kernel x eps x d) u/2).

    All degree-two terms commute and each squares to zero.
    No Wick theorem or Pfaffian library is used.
    """
    r = len(kernel)
    f = {0: 1}
    for block, spin in waves:
        f = exterior_multiply(f, wave(block, spin))
    for i, j, a, b in product(range(r), range(r), range(4), range(4)):
        # The bitset orders the second spin first when i > j.
        w = (-1 if i <= j else 1) * kernel[i][j] * d[a][b]
        if w:
            bit = (1 << (8*i+a)) | (1 << (8*j+4+b))
            f = exterior_multiply(f, {0: 1, bit: w})
    return f.get((1 << (8*r))-1, 0)


def check_odd():
    identity = [[int(i == j) for i in range(4)] for j in range(4)]
    singular = [[1, 0, 0, 0], [0, 2, 0, 0], [0, 0, 3, 0], [0, 0, 0, 0]]
    dense = [[1, 3, 4, 5], [3, 0, 2, 1], [4, 2, 7, 1], [5, 1, 1, 2]]
    basis = ((1, 0), (0, 1))
    rotated = ((2, -1), (1, 3))
    probes = 0
    for d in (identity, singular, dense):
        c = det4(d)
        assert odd_integral(d, [[1]], []) == c
        for l, m in (basis, rotated, ((1, 2), (2, 4))):
            bracket = l[0]*m[1] - l[1]*m[0]
            assert odd_integral(d, [[1]], [(0, l)]) == 0
            assert odd_integral(d, [[1]], [(0, l), (0, m)]) == bracket**4
        # rho=a/b. Multiply the full two-block kernel by 2b, so the
        # remaining eight unsaturated rows contribute an extra (2b)^4.
        ratios = list(product(range(-4, 5), range(1, 5))) if d == identity else [
            (0, 1), (1, 1), (1, 2), (-2, 3)]
        for a, b in ratios:
            kernel = [[a+b, a-b], [a-b, a+b]]
            for l, m in ([basis, rotated] if (a, b) == (1, 2) else [basis]):
                spin = (l[0]*m[1] - l[1]*m[0])**4
                for i, j in product(range(2), repeat=2):
                    actual = odd_integral(d, kernel, [(i, l), (j, m)])
                    assert actual == c * spin * (a+b if i == j else b-a)**4
                    disconnected = c * spin * (2*a)**4 if i == j else 0
                    if a == b:
                        assert actual - disconnected == 0
                    if a == 0:
                        assert actual - disconnected == c * spin * b**4
                    probes += 1
    # A second direct test uses unequal charges n_i=r_i^2. Multiply
    # K_0 by b*k and omit 1/r_i in each spinor source until comparing.
    for roots in ((1, 2), (1, 3), (2, 3)):
        k = sum(n*n for n in roots)
        for a, b in ((0, 1), (1, 1), (2, 3), (-1, 2)):
            kernel = [[b*k*(i == j) + (a-b)*roots[i]*roots[j]
                       for j in range(2)] for i in range(2)]
            for i, j in product(range(2), repeat=2):
                l, m = rotated
                actual = odd_integral(dense, kernel, [(i, l), (j, m)])
                spin = (l[0]*m[1] - l[1]*m[0])**4
                num = (b-a)*roots[i]*roots[j] + a*k*(i == j)
                assert actual == det4(dense) * spin * num**4
                probes += 1
    print("PASS direct exterior products and two-centre interpolation:", probes)


@lru_cache(None)
def sigma(k):
    return sum(Q(1, d) for d in range(1, k+1) if k % d == 0)


def partitions(k, minimum=1):
    if k == 0:
        yield ()
    for j in range(minimum, k+1):
        for rest in partitions(k-j, j):
            yield (j,) + rest


def check_measure():
    for k in range(1, 21):
        n = k*k
        # SWY (4.4-5), (4.8), (4.12) on all generators including the centre.
        assert -12*n - 2*n - 6*k + 9*n + 2*n == -3*n - 6*k
        assert Q(-7*n, 2) - 2*n + 4*n == Q(-3*n, 2)
        assert (1j**(n % 4)) * ((-1j)**(n % 4)) == 1
        for parts in partitions(k):
            r = len(parts)
            cross = sum(a*b for i, a in enumerate(parts) for b in parts[:i])
            assert sum(n*n for n in parts) + 2*cross == k*k
            # Relative centres give 16 pi^2. Restoring one common centre
            # gives the same factor in the denominator as in each core.
            assert sum(6*n-4 for n in parts) + 4*(r-1) == 6*k-4
            assert sum(2*n-2 for n in parts) + 2*(r-1) == 2*k-2
            assert sum(Q(n, k) for n in parts) == 1
    # t^4 powers from the Berezin change, then t^-4 from the position.
    assert Q(2**4, 16) == 1
    print("PASS partition and trace normalisations through k=20")


# The first two labels are plus photons. The last two are the degree-four
# waves. The four channels below specify groups that must land on a common
# block, one factor n per Wick pair or per bulk trace. The second entry lists
# the two nonempty partial label sets with a varying quadratic phase.
# Jet variable is beta^2*s/(4h) (or its t or u analogue). In GG the norms
# of labels 2 and 3 are fixed, hence a singleton bulk phase has zero slope.
CHANNELS = {
    "s": ((0b0011, 0b1100), (0b0011, 0b1100)),
    "t": ((0b0101, 0b1010), (0b0101, 0b1010)),
    "u": ((0b1001, 0b0110), (0b1001, 0b0110)),
    "GG": ((0b0011, 0b0100, 0b1000), (0b0011, 0b1100)),
}


def assignments(parts, channel, rho):
    """Yield (label mask, c power, weight, phase slope) for a partition.

    With e_i=sqrt(n_i/k) the centre kernel is I+(rho-1)e e^T.
    Its determinant is rho and its inverse is I+(1/rho-1)e e^T.
    The four equal-spin entries of each wave can only contract to the
    other wave. This gives the polynomial weight used here, extended to
    rho=0. check_odd() tests it independently at two unit blocks.
    """
    r, k = len(parts), sum(parts)
    groups, varying = CHANNELS[channel]
    for targets in product(range(-1, r), repeat=len(groups)):
        # -1 means this group is absent from the selected monomial.
        hits = [0]*r
        m = 1
        for group, i in zip(groups, targets):
            if i >= 0:
                hits[i] |= group
                m *= parts[i]
        mask = sum(hits)
        if mask & 12 == 0:
            weight, degree = rho**4, r
        elif mask & 12 == 12:
            i = next(i for i, hit in enumerate(hits) if hit & 4)
            j = next(i for i, hit in enumerate(hits) if hit & 8)
            weight = ((1-rho)/k + (rho/parts[i] if i == j else 0))**4
            degree = r-1
        else:
            continue  # A single degree-four wave integrates to zero.
        if weight:
            slope = sum(Q(1, n) for hit, n in zip(hits, parts) if hit in varying)
            yield mask, degree, m * weight, slope


def series(max_k, channel, rho):
    """Build the full series and an independent r=1 series."""
    z = [defaultdict(Q) for _ in range(max_k+1)]
    cores = [defaultdict(Q) for _ in range(max_k+1)]
    for k in range(1, max_k+1):
        for parts in partitions(k):
            multiplicity = prod(factorial(n) for n in Counter(parts).values())
            weight = prod(sigma(n) for n in parts)/multiplicity
            for mask, degree, val, slope in assignments(parts, channel, rho):
                for order, jet in enumerate([val, val*slope]):
                    key = mask, degree, order
                    z[k][key] += weight * jet
                    if len(parts) == 1:
                        cores[k][key] += weight * jet
    return z, cores


def logarithm(z):
    """Compute log(1+Z) by z dZ/dz=(1+Z) z d(log(1+Z))/dz."""
    out = [defaultdict(Q)]
    for k in range(1, len(z)):
        moment = z[k].copy()
        for j in range(1, k):
            for (u, a, p), x in out[j].items():
                for (v, b, q), y in z[k-j].items():
                    if not (u & v) and p+q < 2:
                        moment[u|v, a+b, p+q] -= Q(j, k) * x * y
        out.append(moment)
    return out


def nonzero(table):
    return {k: v for k, v in table.items() if v}


def slope_formula(k, channel, rho):
    """Equation (5), including beta^2/4 and setting beta^2=gamma=1."""
    def same(n):
        return (1-rho+rho*k/n)**4 - (rho*k/n)**4

    answer = Q(0)
    for j in range(1, k//2+1):
        l = k-j
        weight = sigma(j)*sigma(l)/(1+(j == l))
        if channel == "s":
            val = same(j) + same(l)
        elif channel == "GG":
            val = (j*same(j)+l*same(l))/k
        else:
            val = 2*(1-rho)**4
        answer += weight*val
    return answer/(4*k*sigma(k))


def check_logarithm():
    count = 0
    for channel in CHANNELS:
        for rho in map(Q, [0, 1, Q(1, 2), Q(-2, 3), 2]):
            limit = 10
            z, cores = series(limit, channel, rho)
            connected = logarithm(z)
            for k in range(1, limit+1):
                if rho == 1:
                    assert nonzero(connected[k]) == nonzero(cores[k])
                if rho == 0:
                    assert nonzero(connected[k]) == nonzero(z[k])
                lead = sigma(k) * Q(k**len(CHANNELS[channel][0]), k**4)
                assert connected[k][15, 0, 0] == lead
                assert connected[k][15, 0, 1] == 0
                # Restore the phase factor beta^2/4 and c=gamma h only
                # after dividing by the leading tensor.
                result = connected[k][15, 1, 1] / (4*lead)
                assert result == slope_formula(k, channel, rho)
                if k == 2:
                    same = (1+rho)**4 - (2*rho)**4
                    split = (1-rho)**4
                    if channel == "GG":
                        assert result == same/24
                    else:
                        assert result == (same if channel == "s" else split)/12
                if rho == 0:
                    conv = sum(sigma(j)*sigma(k-j) for j in range(1, k))
                    den = 8 if channel == "GG" else 4
                    assert result == conv/(den*k*sigma(k))
                if k >= 2 and 0 < rho < 1:
                    assert slope_formula(k, "s", rho) > slope_formula(k, "t", rho)
                count += 1
    print("PASS labelled logarithm, all powers of c and critical slopes:", count)


if __name__ == "__main__":
    check_odd()
    check_measure()
    check_logarithm()
