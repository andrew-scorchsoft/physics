"""D213. Find a certificate of the directional comparisons, not induced isomorphism.

OpenAI Codex. Input is the strict transitive order on all sampled events.
Use neither a Hasse adjacency list nor a table of device responses here.
"""
from itertools import combinations

BOTH = {m for m in range(32) if m.bit_count() in (2, 3)}
FOUR = {m for m in range(32) if m.bit_count() == 4}


def find_certificate(successors):
    """Return anchors, then (early/late, mask, witness) tuples or None.

    Each entry successors[i] lists every event strictly after i by index.
    Invalid strict orders raise ValueError. A miss has no flatness implication.
    """
    out = [set(row) for row in successors]
    n = len(out)
    incoming = [set() for _ in out]
    for i, row in enumerate(out):
        if i in row or any(not isinstance(j, int) or not 0 <= j < n for j in row):
            raise ValueError("bad strict order or index")
        for j in row:
            if not out[j] <= row:
                raise ValueError("supply transitive comparisons")
            incoming[j].add(i)
    if n < 50:
        return None
    # Each anchor occurs in four pairs and six triples in either direction.
    possible = [i for i in range(n) if min(len(out[i]), len(incoming[i])) >= 10]
    for anchors in combinations(possible, 5):
        if any(set(anchors) & out[i] for i in anchors):
            continue
        early, late = {}, {}
        for j in range(n):
            if j in anchors:
                continue
            for neighbours, masks in ((out[j], early), (incoming[j], late)):
                mask = sum(1 << b for b, i in enumerate(anchors) if i in neighbours)
                if mask in BOTH or mask in FOUR:
                    masks.setdefault(mask, j)
        if not (BOTH <= early.keys() and BOTH <= late.keys()
                and FOUR <= (early.keys() | late.keys())):
            continue
        witnesses = [(side, m, rows[m]) for side, rows in
                     (("early", early), ("late", late)) for m in sorted(BOTH)]
        for m in sorted(FOUR):
            witnesses.append(("late", m, late[m]) if m in late else ("early", m, early[m]))
        assert len({j for _, _, j in witnesses}) == 45
        return anchors, tuple(witnesses)
    return None


def fixture(early_fours=frozenset(), complete=True):
    """Combinatorial unit fixture. A valid order is supplied by construction."""
    early_fours = set(early_fours)
    if not early_fours <= FOUR:
        raise ValueError("invalid four-subset")
    left = sorted(BOTH | set(early_fours))
    right = sorted(BOTH | (FOUR - early_fours))
    out = [set() for _ in range(50)]
    for j, mask in enumerate(left, start=5):
        out[j].update(i for i in range(5) if mask & (1 << i))
    for j, mask in enumerate(right, start=5 + len(left)):
        for i in range(5):
            if mask & (1 << i):
                out[i].add(j)
        for k, other in enumerate(left, start=5):
            if complete or mask & other:
                out[k].add(j)
    return out


if __name__ == "__main__":
    for bits in range(32):
        early = {m for i, m in enumerate(sorted(FOUR)) if bits & (1 << i)}
        for complete in (True, False):
            table = fixture(early, complete)
            anchors, witnesses = find_certificate(table)
            assert set(anchors) == set(range(5)) and len(witnesses) == 45
    assert sum(map(len, fixture())) == 620
    assert sum(map(len, fixture(complete=False))) == 570
    assert find_certificate([set(range(i+1, 50)) for i in range(50)]) is None
    assert find_certificate([set() for _ in range(50)]) is None
    invalid = fixture()
    invalid[5].remove(next(iter(invalid[min(invalid[5])])))
    try:
        find_certificate(invalid)
    except ValueError:
        pass
    else:
        raise AssertionError("nontransitive input accepted")
    print("64 combinatorial fixtures, chain, antichain and invalid input checked.")
