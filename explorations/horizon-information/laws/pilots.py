"""D136 signed pilot. All events below the slice, full transitive order.
Each sparse/dense pilot set contains just the revealed FAR events in that
stream. Each input to score() uses one measurement colour at one scale.
The signed values are scores, not probabilities.
"""
from itertools import combinations, product
from math import fsum
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "observers"))
from estimate import C, MINUS, scores


def predict(future, sparse, dense):
    def reached(points):
        return set().union(*(future[i] for i in points))
    small, large = reached(sparse), reached(dense)
    return [2*int(i in large)-int(i in small) for i in range(len(future))]


def score(future, z, colour):
    first = second = mixed = 0
    for i in colour:
        cap = future[i] & colour
        if len(cap) == 1:
            first += z[next(iter(cap))]-z[i]
        elif len(cap) == 2:
            j, k = cap
            second += z[j]*z[k]-z[i]
            if k in future[j]:
                mixed += z[k]-z[j]
            if j in future[k]:
                mixed += z[j]-z[k]
    return first, second, mixed


def estimate(future, sparse, dense, measurement, density, k, rng):
    """Density is original intensity. k is the base number of colours.
    Caller splits original points independently in proportions 1:4:5.
    Pilot sets retain only revealed far points. Use every measurement point.
    """
    z = predict(future, sparse, dense)
    h = (2*k/density)**.25
    terms = []
    for j, weight in enumerate((-2.5, 4., -1.5), start=1):
        count = k*j**4
        groups = {}
        for i in measurement:
            groups.setdefault(rng.randrange(count), set()).add(i)
        terms.append(weight*j*j*fsum(sum(a*b for a,b in zip(MINUS,score(future,z,c)))
                                    for c in groups.values())/count)
    return h*fsum(terms)/C


def check():
    # All transitively closed strict orders consistent with the index order.
    n = 5
    pairs = list(combinations(range(n), 2))
    count = 0
    for flags in product([0, 1], repeat=len(pairs)):
        future = [set() for _ in range(n)]
        for flag, (i,j) in zip(flags, pairs):
            if flag:
                future[i].add(j)
        if any(not future[j] <= row for row in future for j in row):
            continue
        for z in product([0, 1], repeat=n):
            far = {i for i in range(n) if z[i]}
            if any(not future[i] <= far for i in far):
                continue
            assert score(future, z, set(range(n))) == scores(future, far, 1)
            count += 1
    assert predict([{2,3}, {3,4}, set(), set(), set()], {0}, {1}) == [0,0,-1,1,2]
    print(count, "order and label tests passed")


if __name__ == "__main__":
    check()
