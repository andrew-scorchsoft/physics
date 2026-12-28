"""G31 supplement. Input is a transitive strict order with complete caps.
Run this file to check the extrapolation and exact label protocol.
"""
from fractions import Fraction
from itertools import permutations, product
from math import comb, fsum, isclose
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "observers"))
from estimate import scores, C, MINUS, DA, estimate


def weights(s):
    """Interpolation at zero, derivative at zero, for nodes 1,...,s."""
    if not isinstance(s, int) or s < 2:
        raise ValueError("integer s >= 2 required")
    harmonic = sum(Fraction(1, j) for j in range(1, s+1))
    for j in range(1, s+1):
        a = (-1)**(j-1)*comb(s, j)
        yield a, a*(Fraction(1, j)-harmonic)


def infer(future, far, s=3):
    """Unknown constant density. Return integrated minus / V^.25, area / V^.5.
    Clip area at a supplied positive class floor before forming any ratio.
    """
    rule = list(weights(s))
    n = len(future)
    if not n:
        return 0., 0.
    k = 1 << (((n**(s-1)).bit_length()-1)//(s+1))
    h = (k/n)**.25
    derivative, area = [], []
    for j, (a, w) in enumerate(rule, 1):
        y = scores(future, far, k*j**4)
        derivative.append(float(w)*j*j*fsum(b*z for b, z in zip(MINUS, y)))
        area.append(a*j*j*y[0])
    return h*fsum(derivative)/C, h*h*fsum(area)/DA


def recover(future, supplied, order, ask):
    """Visit unsupplied indices in order. ask(i) returns True iff far."""
    known = dict(supplied)
    queries = 0
    for i in order:
        if i in known:
            continue
        if any(f and i in future[j] for j, f in known.items()):
            known[i] = True
        elif any(j in known and not known[j] for j in future[i]):
            known[i] = False
        else:
            known[i] = ask(i)
            queries += 1
    return known, queries


def check():
    for s in range(2, 9):
        for power in range(s):
            for column in (0, 1):
                assert sum(pair[column]*j**power for j, pair in
                           enumerate(weights(s), 1)) == int(power == column)
    future = [{1, 2, 3, 4}, {3}, {3, 4}, set(), set()]
    indices = range(len(future))
    count = 0
    for bits in product([False, True], repeat=len(future)):
        far = {i for i in indices if bits[i]}
        if any(future[i]-far for i in far):
            continue
        assert isclose(infer(future, far, 2)[0], estimate(future, far)[1], abs_tol=1e-12)
        for given in ({}, {2: bits[2]}, {0: bits[0], 4: bits[4]}):
            expected = 0
            for i in indices:
                witnesses = ({j for j in far if i in future[j]} if bits[i]
                             else future[i]-far)
                if i not in given and not witnesses.intersection(given):
                    expected += Fraction(1, 1+len(witnesses))
            total = trials = 0
            for order in permutations(set(indices)-given.keys()):
                labels, questions = recover(future, given, order, bits.__getitem__)
                assert all(labels[i] == bits[i] for i in indices)
                total += questions
                trials += 1
            assert Fraction(total, trials) == expected
            count += trials
    print("Exact moments through s=8, two-level contrast and", count, "label trials passed")


if __name__ == "__main__":
    check()
