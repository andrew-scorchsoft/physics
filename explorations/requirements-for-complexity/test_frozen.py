"""Exact channel enumeration for P33. Run with python test_frozen.py [--exact]."""

import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb


ERASE = Q(1, 4)
FLIP = Q(1, 8)
BITS = (0, 1)
GRID = [(k, t, r) for k in (2, 4, 8) for t in (1, k) for r in (1, 3, 5)]
GRID.append((6, 3, 7))
HUB_SIZES = (2, 3, 5)
MODES = ("erasure", "flip", "outage", "local", "disconnected")


def faults(n, p):
    """List each distinct fault vector with its own probability."""
    for pattern in product(BITS, repeat=n):
        mass = Q(1)
        for flag in pattern:
            mass *= p if flag else 1 - p
        yield pattern, mass


def advance(steps, event):
    """Accumulate the law on 'still perfect' and absorbing 'already failed'."""
    alive, failed = Q(1), Q(0)
    for _ in range(steps):
        failed += alive * event[False]
        alive *= event[True]
    if alive + failed != 1:
        raise ValueError("lost probability in product enumeration")
    return failed, alive


@lru_cache(None)
def port(mode, r):
    """One independent port. Enumerate fresh data, query, fallback and channel."""
    tally = [Q(0), Q(0)]
    for damage, mass in faults(r, ERASE if mode == "erasure" else FLIP):
        for msg, mask, guess in product(BITS, repeat=3):
            if mode == "erasure":
                cells = [None if bad else msg for bad in damage]
                read = next((x for x in cells if x is not None), guess)
            else:
                cells = [msg ^ bad for bad in damage]
                read = int(cells.count(1) > cells.count(0))
            tally[(read ^ mask) == (msg ^ mask)] += mass / 8
    return tuple(tally)


@lru_cache(None)
def control(mode, k):
    """Word-level controls. An outage is a single draw for the whole bank."""
    words = range(1 << k)
    events = list(faults(1, ERASE)) if mode == "outage" else [((0,), Q(1))]
    tally = [Q(0), Q(0)]
    for (down,), mass in events:
        delivered = mode != "disconnected" and not down
        counts = [0, 0]
        for msg in words:
            candidates = (msg,) if delivered else words
            for mask in words:
                correct = msg ^ mask
                for read in candidates:
                    counts[(read ^ mask) == correct] += 1
        for ok in BITS:
            tally[ok] += mass * Q(counts[ok], sum(counts))
    return tuple(tally)


def hub(k):
    """Create one shared erasure pattern, then execute each port's decoder."""
    words = range(1 << k)
    tally = [Q(0), Q(0)]
    for damage, mass in faults(k, ERASE):
        counts = [0, 0]
        for msg in words:
            bits = [(msg >> i) & 1 for i in range(k)]
            sender = [bits[0]] + [bits[0] ^ x for x in bits[1:]]
            cells = [None if bad else x for x, bad in zip(sender, damage)]
            read = [cells[0]]
            for spoke in cells[1:]:
                read.append(None if None in (cells[0], spoke) else cells[0] ^ spoke)
            # Each missing output has its own fair guess, even if the hub failed.
            choices = [BITS if x is None else (x,) for x in read]
            for answers in product(*choices):
                result = sum(x << i for i, x in enumerate(answers))
                for mask in words:
                    counts[(result ^ mask) == (msg ^ mask)] += 1
        for ok in BITS:
            tally[ok] += mass * Q(counts[ok], sum(counts))
    return tuple(tally)


def observe(mode, k, t, r):
    if mode == "hub":
        epoch = hub(k)
    elif mode in ("erasure", "flip"):
        epoch = advance(k, port(mode, r))
    else:
        epoch = control(mode, k)
    return advance(t, epoch)[True]


def joint_small(mode):
    """Independent check at (2,1,3), expanding both ports simultaneously."""
    denominator = 8 if mode == "flip" else 4
    weights = [0, 0]
    for flags in product(BITS, repeat=6):
        ways = (denominator - 1) ** flags.count(0)
        for message, mask, guesses in product(range(4), repeat=3):
            output = 0
            for i in range(2):
                samples = []
                for bad in flags[i * 3:i * 3 + 3]:
                    if not (bad and mode == "erasure"):
                        samples.append(((message >> i) & 1) ^ bad)
                if samples:
                    read = sorted(samples)[len(samples) // 2]
                else:
                    read = (guesses >> i) & 1
                output |= (read ^ ((mask >> i) & 1)) << i
            weights[output == (message ^ mask)] += ways
    return Q(weights[1], sum(weights))


# Frozen analytic references enter only the comparison, never the enumeration.
def predict(mode, k, t, r):
    if mode == "erasure":
        return (1 - ERASE**r / 2) ** (k * t)
    if mode == "flip":
        e = sum(comb(r, j) * FLIP**j * (1 - FLIP)**(r - j)
                for j in range(r // 2 + 1, r + 1))
        return (1 - e) ** (k * t)
    if mode == "outage":
        return (1 - ERASE + ERASE / (1 << k)) ** t
    if mode == "local":
        return Q(1)
    if mode == "disconnected":
        return Q(1, 1 << (k * t))
    if mode == "hub":
        return ERASE / (1 << k) + (1 - ERASE) * (1 - ERASE / 2) ** (k - 1)
    raise ValueError(mode)


def run(exact=False):
    cases = [(mode, *args) for mode in MODES for args in GRID]
    cases += [("hub", k, 1, None) for k in HUB_SIZES]
    observed = {case: observe(*case) for case in cases}
    if len(observed) != len(cases):
        raise ValueError("duplicate cases")
    for mode in ("erasure", "flip"):
        if joint_small(mode) != observed[mode, 2, 1, 3]:
            raise ValueError(f"joint enumeration disagrees for {mode}")
    bad = 0
    biggest = Q(0)
    if exact:
        print("mode,k,T,r,observed,predicted,absolute_difference")
    for case, got in observed.items():
        target = predict(*case)
        error = abs(got - target)
        if exact or error:
            mode, k, t, r = case
            print(mode, k, t, r or "-", got, target, error, sep=",")
        bad += int(error != 0)
        biggest = max(biggest, error)
    print(f"{len(cases)} cases, {bad} discrepancies, maximum absolute difference {biggest}")
    if bad:
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact", action="store_true", help="show all rational comparisons")
    run(parser.parse_args().exact)
