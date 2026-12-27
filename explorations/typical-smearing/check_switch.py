"""Exact finite checks of GEOMETRY §5, BYPASS §2 and LOG-GEOMETRY §3.

Run python explorations/typical-smearing/check_switch.py. Only the standard
library is needed. Vary all seven optional points and use both signed integer
weights and the six-layer rule. These checks test chain counting, not the
continuum estimates.
"""

from fractions import Fraction
from itertools import combinations
from math import comb


# Integer null coordinates (t+x, t-x), with the other two directions zero.
# All coordinates on each axis are distinct. Keep squared durations < 120.
P, w, p, q, v, Q = (-22, -22), (-20, -2), (0, 0), (8, 8), (10, 28), (30, 30)
S, C, D, R = (-18, -20), (-17, -3), (11, 25), (28, 26)
H, G = (-24, -25), (33, 32)
shared = (6, 2)
inside = [(1, 3), (3, 1), (4, 4), shared, (7, 7)]
# A and B can affect jump counts without lying between p and q.
A, B = (2, -1), (9, 6)


def before(x, y):
    return x[0] < y[0] and x[1] < y[1]


def retained(x, y):
    return before(x, y) and (y[0] - x[0]) * (y[1] - x[1]) < 120


def subsets(points):
    for n in range(len(points) + 1):
        for xs in combinations(points, n):
            yield set(xs)


def direct(background, marks, source, receiver, U):
    """Recompute the entire sampled detector for every switch setting."""
    vertices = sorted(background | set(marks))
    incoming = {y: [(x, {z for z in vertices if before(x, z) and before(z, y)})
                    for x in vertices if retained(x, y)] for y in vertices}
    total = 0
    for bits in subsets(marks):
        present = background | bits
        field = {}
        for y in vertices:
            if y in present:
                field[y] = source.get(y, 0) + sum(
                    field[x] * U[len(interval & present)]
                    for x, interval in incoming[y] if x in present)
        value = sum(receiver.get(y, 0) * f for y, f in field.items())
        total += (-1)**(len(marks) - len(bits)) * value
    return total


def central(background, U):
    """Expand the two central differences, using only background counts."""
    middle = [s for s in background if before(p, s) and before(s, q)]

    def edge(x, y, jump=False):
        if not retained(x, y):
            return 0
        count = sum(before(x, z) and before(z, y) for z in background)
        return U[count + 1] - U[count] if jump else U[count]

    def F(x, y):
        # Enumerate chains by their first step.
        return edge(x, y) + sum(edge(x, z) * F(z, y) for z in middle
                                if before(x, z) and before(z, y))

    left = {s: edge(w, s, True) for s in middle}
    right = {s: edge(s, v, True) for s in middle}
    visits = U[0]**2 * F(p, q)
    skip_p = sum(left[s] * F(s, q) * U[0] for s in middle)
    skip_q = sum(U[0] * F(p, s) * right[s] for s in middle)
    distinct = sum(left[s] * F(s, t) * right[t] for s in middle
                   for t in middle if before(s, t))
    common = sum(left[s] * right[s] for s in middle)
    return visits, skip_p, skip_q, distinct, common


def compare(extra, U, six):
    # S and R can contribute through C and D, but S cannot reach w and
    # v cannot reach R. All four consecutive outer links are empty.
    background = {S, C, D, R} | extra
    source, receiver = {P: 2, S: 5}, {Q: 3, R: 7}
    marks = [w, p, q, v]
    left, right = source[P] * U[0], receiver[Q] * U[0]
    if six:
        marks += [P, Q]
        background.update([H, G])
        source[H], receiver[G] = 11, 13
        # H can visit P en route to w or jump across P. Reverse at Q.
        change = U[0]**2 + U[1] - U[0]
        left += source[H] * change
        right += receiver[G] * change
    else:
        background.update([P, Q])

    exact = direct(background, marks, source, receiver, U)
    parts = tuple(left * term * right for term in central(background, U))
    if exact != sum(parts):
        raise AssertionError((marks, extra, exact, parts))
    return parts


def six_layer():
    """D49 MEAN §1 and PROOF §1 with epsilon = 1/2, as exact rationals."""
    a = "1 -11.162625 34.121125 -54.2645 47.01 -16.704"
    b = [Fraction(s) / Fraction(79403, 80000) for s in a.split()]
    return [sum(comb(n, j) * c for j, c in enumerate(b)) / 2**(n + 1)
            for n in range(20)]


def main():
    integers = [(-1)**k * (k*k + 2) for k in range(20)]
    # With just one interior vertex, both single skips and the shared
    # vertex contribute. A separate case needs two distinct vertices.
    parts = compare({A, shared, B}, integers, False)
    distinct = compare({(1, 3), (7, 7)}, integers, False)[3]
    if sum(parts) == parts[0] or not all((parts[1], parts[2], parts[4], distinct)):
        raise AssertionError("A central bypass control lost sensitivity")
    print(f"Shared vertex: full {sum(parts)}, visits only {parts[0]}, "
          f"without shared term {sum(parts[:-1])}.")
    # Drop the outer count differences alone, still allowing H -> P -> w
    # and v -> Q -> G. This must fail even with the correct central sum.
    full = sum(compare({A, shared, B}, integers, True))
    u = integers[0]
    middle = sum(central({A, shared, B}, integers))
    no_outer_skips = (2*u + 11*u**2) * middle * (3*u + 13*u**2)
    if full == no_outer_skips:
        raise AssertionError("The outer bypass control lost sensitivity")
    print(f"Six marks: full {full}, without outer skips {no_outer_skips}.")
    for six in (False, True):
        cases = 0
        for U in (integers, six_layer()):
            for extra in subsets(inside + [A, B]):
                compare(extra, U, six)
                cases += 1
        print(f"All {cases} cases with {6 if six else 4} marks match exactly.")


if __name__ == "__main__":
    main()
