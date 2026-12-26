"""Theorem 4, the linear-algebra step, checked exactly: whatever change of the
moments up to degree d a kick causes, a causal response field produces it.
Uses readings x1,x2,x3, any kick time, and random targets."""
import itertools, random
from exact import *


def mono(a, x):
    return Fr(x[0]**a[0] * x[1]**a[1] * x[2]**a[2])


def main():
    rng = random.Random(5)
    pts = list(itertools.product(range(-2, 3), repeat=3))         # uniform measure
    for d in (3, 4):
        mons = [a for a in itertools.product(range(d + 1), repeat=3) if sum(a) <= d]
        low = [a for a in mons if sum(a) < d]
        mom = {}
        def E(a):
            if a not in mom:
                mom[a] = sum(mono(a, x) for x in pts) / len(pts)
            return mom[a]
        for s in (0, 1):                                           # kick just after reading s
            fut = range(s + 1, 3)
            alphas = [a for a in mons if any(a[t] for t in fut)]
            def entry(al, t, b):
                if al[t] == 0:
                    return Fr(0)
                return al[t] * E(tuple(al[i] + b[i] - (i == t) for i in range(3)))
            M = [[entry(al, t, b) for t in fut for b in low] for al in alphas]
            target = [Fr(rng.randint(-9, 9)) for _ in alphas]
            sol = solve(M, target)
            assert sol is not None
            assert all(sum(m * v for m, v in zip(r, sol)) == y for r, y in zip(M, target))
            print(f'  degree {d}, kick after reading {s + 1}: {len(alphas)} arbitrary moment responses matched exactly')
    # planted failure: ask for a change in a moment of the past
    M.append([Fr(0)] * len(M[0]))
    assert solve(M, target + [Fr(1)]) is None
    print('  planted acausal response rejected')


if __name__ == '__main__':
    main()
