"""Check the marked-chain recursion in PROOF.md §2 by exact integer arithmetic.

Run with python explorations/smearing-limit/check_contacts.py. The standard
library suffices. Compare inclusion–exclusion over all subsets of inserted
points with the recursion over visits and changed edges. Each edge has its
own table of weights indexed by the number of inserted points in its open
interval. The table absorbs any fixed contribution from ordinary points.

Two small cases isolate the common endpoint of two changed edges. A further
360 cases use ten ordinary points, one to six marks, random signed integer
weights, and both total and partial causal orders. This checks the counting
of chains and contacts. It does not test the continuum estimates.
"""

from math import comb
from random import Random


def compare(marks, weights, source, receiver):
    """Vertices are numbered by time. A key (x, y) means x precedes y."""
    vertices = range(len(source))
    ordinary = [x for x in vertices if x not in marks]
    n = len(marks)

    def response(mask):
        inserted = [z for i, z in enumerate(marks) if mask & (1 << i)]
        field = {}
        for y in sorted(ordinary + inserted):
            value = source[y]
            for x in field:
                if (x, y) in weights:
                    count = sum((x, z) in weights and (z, y) in weights
                                for z in inserted)
                    value += field[x] * weights[x, y][count]
            field[y] = value
        return sum(value * receiver[y] for y, value in field.items())

    direct = sum((-1)**(n - mask.bit_count()) * response(mask)
                 for mask in range(1 << n))

    # The ordinary part can be evaluated at any vertex, including a future
    # visit. Only ordinary vertices may propagate in this step.
    def propagate(initial):
        field = {}
        for y in vertices:
            field[y] = initial[y] + sum(field[x] * weights[x, y][0]
                                        for x in ordinary if (x, y) in weights)
        return field

    difference = {
        (x, y, m): sum((-1)**(m - l) * comb(m, l) * table[l]
                       for l in range(m + 1))
        for (x, y), table in weights.items() for m in range(1, n + 1)
    }

    def recurse(field, atom, i):
        ends = [(x, field[x]) for x in ordinary] + atom
        if i == n:
            return sum(value * receiver[x] for x, value in ends)

        # Visit the next mark. Its atom can start a changed edge immediately.
        z = marks[i]
        first_step = [field[z] * weights[z, y][0] if (z, y) in weights else 0
                      for y in vertices]
        total = recurse(propagate(first_step), [(z, field[z])], i + 1)

        # Alternatively, one edge jumps a nonempty consecutive block. The
        # identity in propagate lets its endpoint also start the next edge.
        for j in range(i + 1, n + 1):
            block = marks[i:j]
            starts = [(x, value) for x, value in ends
                      if all((x, z) in weights for z in block)]
            changed = [0] * len(vertices)
            for y in vertices:
                if all((z, y) in weights for z in block):
                    changed[y] = sum(value * difference[x, y, j - i]
                                     for x, value in starts)
            total += recurse(propagate(changed), [], j)
        return total

    recursive = recurse(propagate(source), [], 0)
    if recursive != direct:
        raise AssertionError((marks, recursive, direct))
    return direct


def check_shared_endpoints():
    # Only the path 0 -> 2 -> 4 can contribute. Both edges need their
    # interior mark, and vertex 2 is either ordinary or itself inserted.
    for marks in ([1, 3], [1, 2, 3]):
        weights = {(x, y): [0] * (len(marks) + 1)
                   for y in range(5) for x in range(y)}
        weights[0, 2][1] = 2
        weights[2, 4][1] = 3
        if compare(marks, weights, [1, 0, 0, 0, 0], [0, 0, 0, 0, 1]) != 6:
            raise AssertionError(f"Missing shared endpoint for marks {marks}")


def main():
    check_shared_endpoints()
    rng = Random(67139)
    cases = 0
    for partial in (False, True):
        for n in range(1, 7):
            for _ in range(30):
                vertices = range(n + 10)
                position = [rng.randrange(-3, 4) if partial else 0 for _ in vertices]
                marks = sorted(rng.sample(range(1, n + 9), n))
                weights = {(x, y): [rng.randrange(-3, 4) for _ in range(n + 1)]
                           for y in vertices for x in range(y)
                           if y - x > abs(position[y] - position[x])}
                source = [rng.randrange(-3, 4) for _ in vertices]
                receiver = [rng.randrange(-3, 4) for _ in vertices]
                compare(marks, weights, source, receiver)
                cases += 1
    print(f"Both shared endpoints checked. All {cases} random cases match exactly.")


if __name__ == "__main__":
    main()
