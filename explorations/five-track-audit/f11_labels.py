"""Adversarial F11 check. A fixed query schedule, hidden centre label, constant transcript."""

import itertools as it
from fractions import Fraction as F
from math import prod

V = [p for p in it.product((-1, 1), repeat=3) if prod(p) == 1]
labels = range(5)


def order(centre, m):
    anchors = dict(zip([i for i in labels if i != centre], V))
    anchors[centre] = (0, 0, 0)
    reported = {}
    wrong = set()
    for sign in (-1, 1):
        for n in range(2, 4 + (sign > 0)):
            for mask in it.combinations(labels, n):
                p = [2 * sum(anchors[i][j] for i in mask) for j in range(3)]
                for copy in range(m):
                    # Distinct witnesses, perturb spatial x by at most 0.001.
                    x = [p[0] + F(copy, 1000 * m), *p[1:]]
                    t2 = sum(a * a for a in p) + (1 if centre in mask else F(-1, 2))
                    if not any(p):
                        t2 = 4
                    for i in labels:
                        d = t2 - sum((a - b) ** 2 for a, b in zip(x, anchors[i]))
                        assert d
                        key = sign, mask, copy, i
                        reported[key] = i in mask
                        if (d > 0) != reported[key]:
                            wrong.add(key)
    assert len(wrong) == m
    return reported, wrong


for m in [1, 2, 6]:
    evidence = [order(c, m) for c in labels]
    rep = evidence[0][0]
    assert all(r == rep for r, w in evidence)
    probabilities = [F(sum(key in w for r, w in evidence), 5) for key in rep]
    delta = max(probabilities)
    assert len(rep) == 225 * m and delta == F(1, 5)
    print(
        m,
        len(rep),
        "constant answer transcript, max risk given any prefix of answers",
        delta,
        "claimed power of risk",
        delta**m,
        "actual false acceptance 1",
    )


# Even if the history includes actual past errors, test first copies of the five
# potentially bad bits in label order before testing the remaining copies.
# Given survival before position j and no true discrepancy encountered yet,
# the centre is uniform on the remaining labels. If j is that centre, flip
# its first bit with chance (5-j)/5. Later flips each have probability 1/5.
for m in (1, 2, 6):
    d = F(1, 5)
    total = 0
    for j in range(5):
        first = F(5 - j, 5)
        assert F(1, 5 - j) * first == d
        total += F(1, 5) * first * d ** (m - 1)
    assert total == 3 * d**m
    print(
        m, "including past truth, before revealing current truth", total, "versus", d**m
    )
