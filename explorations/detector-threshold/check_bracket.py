"""Finite checks for BRACKET.md (D72). Run with Python and assertions enabled.

Compare the expanded D49 patterns with an independent enumeration by runs.
Test the signed recurrence on synthetic weights and check numerical margins
in ordinary floating point. These checks do not certify the integral bounds.
"""

from collections import Counter
from itertools import product
from math import exp, expm1, isclose, log, pi, prod, sqrt
from random import Random

from check_patterns import expand, patterns


def by_runs(n):
    """Choose visits, then cut each run into blocks, then choose contacts."""
    for visited in product((False, True), repeat=n):
        gaps = [i for i in range(n - 1) if not (visited[i] or visited[i + 1])]
        for cuts in product((False, True), repeat=len(gaps)):
            split = dict(zip(gaps, cuts))
            blocks = []
            for i, visit in enumerate(visited):
                if visit:
                    blocks.append("V")
                elif i == 0 or visited[i - 1] or split[i - 1]:
                    blocks.append(1)
                else:
                    blocks[-1] += 1
            # Two visits must be distinct. Otherwise the adjacent blocks
            # may share a vertex (I) or have ordinary propagation (R).
            choices = ["R" if a == b == "V" else "IR"
                       for a, b in zip(blocks, blocks[1:])]
            for links in product(*choices):
                yield "".join(c + str(b) for c, b in zip(("",) + links, blocks))


def check_patterns():
    total = 0
    for n in range(1, 10):
        original = Counter(s for word in patterns(n) for s in expand(word))
        assert Counter(by_runs(n)) == original, n
        total += original.total()
    assert total == 257114
    print(f"Expanded patterns matched through order 9: {total:,}")


def check_recurrence():
    rng = Random(1655)
    largest = 0
    for n in range(1, 151):
        # 0 and n+1 are the exterior endpoints. Each edge includes the
        # sum over all subdivisions of the marks skipped by that edge.
        edge = [[0.0] * (n + 2) for _ in range(n + 2)]
        for i in range(n + 1):
            edge[i][i + 1] = rng.uniform(1, 1.02)
            for j in range(i + 2, n + 2):
                edge[i][j] = rng.uniform(-1, 1) * 0.095 * 0.19**(j - i - 2)

        # Direct sum by the last visited vertex before j, without dividing.
        direct = [1.0]
        for j in range(1, n + 2):
            direct.append(sum(direct[k] * edge[k][j] for k in range(j)))

        # Normalised sum by the last run ending at i, including m=i.
        z = {-1: 1.0, 0: 1.0}
        for i in range(1, n + 1):
            z[i] = z[i - 1]
            removed = edge[i][i + 1]
            for m in range(1, i + 1):
                removed *= edge[i - m][i - m + 1]
                weight = edge[i - m][i + 1] / removed
                z[i] += weight * z[i - m - 1]
            assert z[i] >= 0.8 * z[i - 1]
        baseline = prod(edge[k][k + 1] for k in range(n + 1))
        largest = max(largest, abs(z[n] * baseline / direct[-1] - 1))
    assert largest < 1e-12
    print(f"Signed recurrence through order 150, max relative error {largest:.3g}")


def check_constants():
    # Geometry at the smallest T and the conservative lower bound for E.
    T, d, E = 1e5, 0.025, 598
    assert 120 * (5 - 3*d/T) > E
    assert 1.9**2 - (1.6/(1 - 3*d/(5*T)) + 0.1)**2 - 0.02 > 0.699
    assert sqrt(1 - 4*0.015/(0.699*E**2)) / 2 > 0.49
    assert 0.49 * 0.2*pi / 4 > 0.05
    assert 0.49 * 0.9 * sqrt(0.699) - 0.1 > 0.26
    b = 0.05 * 0.014**2 * 0.1**4
    assert isclose(b, 9.8e-10)

    # Local kernel, exterior cones and single-atom legs.
    v = 3e-5
    assert 54.2645 * 80000/79403 < 55
    assert pi/24 * 0.015**2 < v
    error = 110*v + 1.02*expm1(1.02*v)
    assert 1 + error < 80000/79403 < 1.02 - error
    assert pi*(2*d)**4/3 < 7e-6
    assert 3*log(15/64)**2 < 7
    assert exp(3*(log(15/64)**2 - log(1/4)**2)) * (1 + 1.02*7e-6) < 3
    assert 2*0.26**2/2.1 > 0.064 and 2.1*sqrt(0.015/0.26) < 0.51
    assert pi/24 * (2*(0.064*625 - 0.51*sqrt(625)))**2 > 300
    assert 0.015/0.26 < 0.058 and sqrt(pi/2)*625*0.058 < 46
    assert 110*(46/E**2 + 32*exp(-150)) < 0.015
    # With p disjoint full pairs, m <= 2p+2 <= 4p.
    assert pi/24 * (0.52*E)**4 > 400
    tail = 55 * 32 * 2 * exp(-50) * (1 + v)
    assert 2*0.015 + 110*(v + 2.1e-5) + tail < 0.09
    assert 220*v + tail**2 < 0.09**2
    assert max(1 + 1.02*v, sqrt(1 + 1.02**2*v)) < 1.01

    # Loss in the ratio, variance growth and upper endpoint.
    assert 0.09 * 1.01**2 < 0.095 and 0.095/(0.8 - 0.19) < 0.2
    assert 0.6 < 170737*sqrt(6)/(8*79403) < 1
    base = 0.8**2 * sqrt(b) * E**2
    assert base > 7 and log(7)/120 > 0.015
    assert 2*log(0.6*0.8*d*0.1*E) - 28 - 2*log(7) > -60
    upper = (4*log(80*T)**2 + 15*log(T) + 60) / 0.015
    assert 240 < upper < 0.83*T
    assert 8*log(80*T) + 15 < 0.015*upper

    # Absolute norm estimates with powers of T removed.
    assert sqrt(50)*1.26 < 10 and 55*32*2*sqrt(2) < 6000
    assert 25*pi*sqrt(96)/2 < 500 and sqrt(25*pi*sqrt(48)/2) < 23
    assert 6000 * max(500 + 10*1000, 23 + 10*500) < 1e8
    q_at_one = 8 * 1e8 * 1e-10
    assert 11*q_at_one/(1 - q_at_one) < 1
    print(f"Numerical margins passed, base {base:.7f}, U(100000) {upper:.4f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to run these checks.")
    check_constants()
    check_patterns()
    check_recurrence()
