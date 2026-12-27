"""Finite checks of REDUCTION.md and the projected constant in CENTRE.md §2.

Run python explorations/detector-threshold/check_patterns.py from the repo
root. Only the standard library is needed. The counts test the bookkeeping
at orders 3–11. The numerical check uses the limiting step law alone. Neither
check tests the operator bounds, the finite-L limit or the Gaussian law.
"""

from collections import Counter
from itertools import product
from math import exp, fsum, isclose, lgamma, log, pi, sin, sqrt
from re import findall


def patterns(n):
    """Generate D49 marks before combining operations (smearing-limit/PROOF §2).

    V visits a vertex. B starts a changed edge from the ordinary density.
    A visit also leaves an atom that can start a changed edge (C). After an
    unvisited mark the third option is to continue in the same edge (+).
    """
    if n == 1:
        yield from "VB"
        return
    for prefix in patterns(n - 1):
        for mark in ("VBC" if prefix[-1] == "V" else "VB+"):
            yield prefix + mark


def expand(word):
    """Expose the identity I and propagation R between consecutive blocks."""
    blocks = findall(r"V|[BC][+]*", word)
    pieces = []
    for i, block in enumerate(blocks):
        if i:
            # After a changed edge P allows either gap. After a visit the
            # next mark fixes the gap, with C requiring direct contact.
            if blocks[i - 1] == "V":
                pieces.append("I" if block.startswith("C") else "R")
            else:
                pieces.append("IR")
        pieces.append(("V" if block == "V" else str(len(block)),))
    for choice in product(*pieces):
        yield "".join(choice)


def check_order(n):
    leading, reverse = [], []
    for count, word in enumerate(patterns(n), 1):
        # Combine a visit with an edge starting there. Discard exceptional
        # prefixes and terminals costing at most L^-2 in the terminal table.
        ops = findall(r"VC[+]*|V|B[+]*", word)
        last = ops.pop()
        while ops and ops[-1] == "V":
            ops.pop()
        if ops not in ([], ["B"]):
            continue
        if last in ("V", "B", "VC"):
            leading.append(word)
        elif last == "B+":
            reverse.append(word)

    if count != 2 * 3**(n - 1) or len(leading) != 6:
        raise AssertionError((n, count, leading))
    # A single changed count at either end has two possible contacts.
    # At n=3 the two kernels share just one visit.
    middle = "VR" * (n - 3) + "V"
    ends = ("RV", "R1", "I1")
    expected = Counter(a[::-1] + middle + b for a, b in product(ends, repeat=2))
    if Counter(s for word in leading for s in expand(word)) != expected:
        raise AssertionError((n, leading))
    if n >= 4:
        # The reversed two-mark edge must propagate to the first visit.
        # Only the far end may split. Smaller orders are estimated directly.
        start = "2R" + "VR" * (n - 4) + "V"
        actual = Counter(s[::-1] for word in reverse for s in expand(word))
        if actual != Counter(start + b for b in ends):
            raise AssertionError((n, reverse, actual))
    return count


def check_constant(rate, D):
    """At (DX,0), sum the n-step densities and compare with C_D / sqrt(X).

    The density 2 rate² exp(-2 rate u) on u > |x| makes u+x and u-x
    independent exponentials. Their n-step sums are gamma variables. With
    a = rate D X the joint density in (u,x) is twice rate² times the square
    of the Poisson(a) mass at n-1. Parseval gives a second numerical check.
    """
    target = sqrt(rate**3 / (pi * D))
    ratios = []
    for X in (16, 128, 1024):
        a = rate * D * X
        series = fsum(exp(2 * (k * log(a) - a - lgamma(k + 1)))
                      for k in range(int(2 * a) + 1))
        # Integrate the squared modulus of the Poisson characteristic
        # function by midpoints. This checks the truncated series as well.
        m = 1024
        angular = fsum(exp(-4 * a * sin(pi * (j + 0.5) / (2 * m))**2)
                       for j in range(m)) / m
        ratio = 2 * rate**2 * sqrt(X) * series / target
        if not isclose(series, angular, rel_tol=1e-9) or abs(ratio - 1) > 0.1 / a:
            raise AssertionError((rate, D, X, series, angular, ratio))
        ratios.append(f"{ratio:.8f}")
    print(f"λ={rate}, D={D}, ratio to C_D at X=16, 128, 1024: {', '.join(ratios)}")


if __name__ == "__main__":
    total = sum(check_order(n) for n in range(3, 12))
    print(f"{total} patterns at orders 3–11, six retained per order. "
          "Two-mark reversals checked at orders 4–11.")
    check_constant(0.75, 4)
    check_constant(1.25, 6)
