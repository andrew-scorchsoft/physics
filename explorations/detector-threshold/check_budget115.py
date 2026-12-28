"""Exact checks of BUDGET115 and the algebra of CERT115. No inverse draws."""
from fractions import Fraction as Q
from math import comb, factorial, prod


def verify_profile():
    energy = 1024 * Q(2, 3) * prod(Q(2*j, 2*j+3) for j in range(1, 75))
    direct = 2048 * sum(Q((-1)**j * comb(74, j), 2*j+3) for j in range(75))
    assert energy == direct and energy > 1
    peak2 = Q(1024, 75) * Q(74, 75)**74
    assert peak2 < 16
    lower2 = Q(75, 2) * factorial(37)**2 * Q(2, 3)**75
    assert lower2 > (21 * 10**36)**2
    print("Energy", float(energy), "peak squared", float(peak2))


def verify_rows():
    u, l = Q(9, 25), Q(1, 2)
    B, e = 3-u, 1-u/2
    for mu in (Q(0), Q(1, 100), Q(1, 4)):
        t = e*(1+4*mu)-6*mu
        assert t >= Q(14, 100)
        def rows(v):
            a, b, c, d, f = v
            return (((b-a)/l-(c-a))/(B*(1-l)), ((f-d)/t-e*(c-a))/(2*B*u))
        assert rows([Q(1)]*5) == (0, 0)
        # Integer-valued variables with symmetric paired differences at frequency pi/2.
        # cos(pi*k/2) is exact for integer k. Enumerate all paired outcomes.
        def cosine(k):
            return (1, 0, -1, 0)[k % 4]
        def statistic(law):
            return 1-sum(p*q*cosine(i-j) for i,p in law for j,q in law)
        noise = [(0, Q(7, 8)), (1, Q(1, 8))]
        g = 1-statistic(noise)
        signals = [[(0, 1-r), (1, r)] for r in map(lambda k: Q(k, 20), (1,5,3,2,6))]
        clean = list(map(statistic, signals))
        noisy = [statistic([(i+j+n, p*q) for i,p in s for j,q in noise])
                 for n,s in enumerate(signals)]
        assert noisy == [1-g+g*c for c in clean]
        assert rows(noisy) == tuple(g*v for v in rows(clean))
        assert rows(clean)[0] > 0
    print("Common noise factor", g, "verified for both rows")


if __name__ == "__main__":
    verify_profile()
    verify_rows()
