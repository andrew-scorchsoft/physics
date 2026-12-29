"""P47 replay from closed distances and a two-amplitude recurrence."""
from fractions import Fraction
from math import asin, ceil, isqrt, log, sin, sqrt


for m in (17, 33, 65, 129):
    n = 4*m
    audit = ceil(log(n)**2)
    roots = [(min(i, m-i) + rung, sheet)
             for i in range(m) for rung in range(2) for sheet in range(2)]
    # Translations on all three factors are transitive. Hence one row
    # computes the entire symmetric incidence law. A projected shortest
    # path may be padded by one rung flip in the bipartite lift.
    for r in (1, 2, 3, 5, 9, 17, 33, 65, audit, audit+1):
        a = [d+s <= r for d, s in roots]
        b = [d+((d+s) % 2) <= r for d, s in roots]
        assert all(x == b[i ^ (r % 2)] for i, x in enumerate(a))
        assert sum(a) == sum(b)
        mismatches = n*sum(x != y for x, y in zip(a,b))
        assert not mismatches if r % 2 == 0 else r > m//2 or mismatches
        print(n, r, sum(a), Fraction(n, sum(a)), mismatches)

for m in (16, 64, 256, 1024):
    for ell in (1, 2, 3, isqrt(m)//2):
        # Each of m-1 unmarked amplitudes is y/sqrt(m), marked is x/sqrt(m).
        x = y = Fraction(1)
        neg = Fraction(0)
        for _ in range(ell):
            centre = ((m-1)*y-x)/m
            x, y = 2*centre+x, 2*centre-y
            neg += (1-2*neg)/(2*m)
        q = ((x-1)**2+(m-1)*(y-1)**2)/(4*m)
        assert abs(float(q)-sin(ell*asin(1/sqrt(m)))**2) <= 1e-10
        assert neg == (1-Fraction(m-1,m)**ell)/2
        if ell == isqrt(m)//2:
            print("thresholds", "PASS" if q > Fraction(7,10) and neg < Fraction(7,100) else "FAIL")
        print(m, ell, float(q), float(neg))
