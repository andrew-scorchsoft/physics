"""P47, MENU.md at 98c3f2f0. Independent synthetic test by OpenAI Codex.

Can a passive packing certificate hide changes to named reach, and what
minus probability does the full coherent address give at the frozen cost?
A wrong permutation, packing, probability or threshold falsifies P47.
Run python growing.py > growing.txt. Standard library, no sampling.
"""
from collections import deque
from fractions import Fraction
from math import asin, ceil, comb, isqrt, log, sin, sqrt


def network(m, swap):
    # Label 4*i + 2*b + s means cycle site i, ladder side b, outer sheet s.
    # The low bit is swapped on *columns*, including the original diagonal.
    n = 4*m
    graph = []
    for x in range(n):
        closed = {x, x ^ 1, x ^ 2, (x-4) % n, (x+4) % n}
        row = {y ^ swap for y in closed}
        row.remove(x)
        assert len(row) == 4
        graph.append(row)
    assert all(x in graph[y] for x, row in enumerate(graph) for y in row)
    if swap:
        assert all((x ^ y) & 1 for x, row in enumerate(graph) for y in row)
    else:
        # This odd cycle rules out isomorphism to the bipartite alternative.
        assert m % 2 and all((x+4) % n in graph[x] for x in range(0, n, 4))
    return graph


def distances(graph, root):
    d = [-1]*len(graph)
    d[root] = 0
    queue = deque([root])
    while queue:
        x = queue.popleft()
        for y in graph[x]:
            if d[y] < 0:
                d[y] = d[x] + 1
                queue.append(y)
    assert min(d) == 0
    return d


def balls(graph, radius):
    # Waiting makes reach equivalent to unweighted distance <= r.
    # Bit y of rows[x] records reach from named source y to reader x.
    n = len(graph)
    shells = [[0]*n for _ in range(radius+1)]
    for x in range(n):
        for y, d in enumerate(distances(graph, x)):
            shells[d][x] |= 1 << y
    rows = [0]*n
    for shell in shells:
        rows = [row | extra for row, extra in zip(rows, shell)]
        yield rows


def packing(rows):
    # Translations of the three coordinates act transitively in each graph.
    # Verify uniform dual and primal weights against every row and column.
    n = len(rows)
    size = rows[0].bit_count()
    w = Fraction(1, size)
    assert all(row.bit_count()*w == 1 for row in rows)
    # Sum each column directly, independently of undirected symmetry.
    assert all(sum((row >> j) & 1 for row in rows)*w == 1 for j in range(n))
    return size, n*w


def audit(m):
    n = 4*m
    scale = ceil(log(n)**2)
    menu = {1, 2, 3, 5, 9, 17, 33, 65, scale, scale+1}
    last = max(max(menu), m//2+2)  # Both graphs are full by this radius.
    graphs = [network(m, swap) for swap in (0, 1)]
    probe = [distances(g, 0)[4] for g in graphs]
    assert probe == [1, 2]
    print(f"m={m} N={n} {'held out' if m >= 65 else 'initial'} "
          f"audit radius={scale} same-sheet neighbour distances={probe}")
    print("  r  ball_A ball_B packing_A packing_B mismatched_entries")
    low = sum(1 << j for j in range(0, n, 2))
    high = low << 1
    for r, (a, b) in enumerate(zip(*(balls(g, last) for g in graphs))):
        # Compare the full labelled matrices, then permute each pair of columns.
        changed = sum((u ^ v).bit_count() for u, v in zip(a, b))
        expected = [((u & low) << 1) | ((u & high) >> 1) for u in a] if r % 2 else a
        assert b == expected, (m, r, "reach permutation")
        if r % 2 and r <= m//2:
            assert changed and a[0] & (1 << (4*r)) and not b[0] & (1 << (4*r))
        size_a, nu_a = packing(a)
        size_b, nu_b = packing(b)
        assert (size_a, nu_a) == (size_b, nu_b)
        if r in menu:
            print(f"{r:3} {size_a:7} {size_b:6} {str(nu_a):>9} {str(nu_b):>9} {changed:18}")
    assert size_a == size_b == n
    print(f"  PASS all radii 0..{last} including every short odd radius")


def reflected(vector, occupied):
    # Input components share a denominator. The output denominator grows by M.
    if occupied is not None:
        vector[occupied] *= -1
    twice_sum = 2*sum(vector)
    return [twice_sum - len(vector)*x for x in vector]


def probabilities(m, occupied):
    # Both branches start uniform. Keep every amplitude, including the
    # component perpendicular to the unoccupied reference after diffusion.
    scale = isqrt(m)
    assert scale**2 == m
    reference, marked = [1]*m, [1]*m
    # All choices of occupied label are conjugate by address permutations.
    # Enumerate the 2M equiprobable classical letters and count words by sign.
    flips = sum(j == occupied and coin for j in range(m) for coin in (0, 1))
    keeps = 2*m-flips
    for steps in range(1, max(3, isqrt(m)//2)+1):
        reference = reflected(reference, None)
        marked = reflected(marked, occupied)
        scale *= m
        assert sum(x*x for x in marked) == sum(x*x for x in reference) == scale**2
        # Count strings with an odd number of phase-changing letters.
        minus = sum(comb(steps, k)*flips**k*keeps**(steps-k)
                    for k in range(1, steps+1, 2))
        coherent = Fraction(sum((x-y)**2 for x, y in zip(marked, reference)), 4*scale**2)
        yield coherent, Fraction(minus, (2*m)**steps)


def detector(m):
    final = isqrt(m)//2
    print(f"M={m} {'held out' if m >= 256 else 'initial'} final L={final}")
    print("  L coherent ordinary | coherent decimal ordinary decimal | abs errors C O")
    values = list(probabilities(m, 0))
    # Check covariance on the other end of the address register.
    assert values == list(probabilities(m, m-1))
    for steps in sorted({1, 2, 3, final}):
        c, o = values[steps-1]
        err_c = abs(float(c) - sin(steps*asin(1/sqrt(m)))**2)
        err_o = abs(float(o) - (1-(1-1/m)**steps)/2)
        print(f"{steps:3} {c} {o} | {float(c):.15f} {float(o):.15f} | {err_c:.3g} {err_o:.3g}")
        assert max(err_c, err_o) <= 1e-10
        if steps == 1:
            assert c != o
    c, o = values[final-1]
    checks = c > Fraction(70, 100), o < Fraction(7, 100)
    print("  Final coherent > 0.70", verdict(checks[0]), "ordinary < 0.07", verdict(checks[1]))
    return all(checks)


def verdict(ok):
    return "PASS" if ok else "FAIL"


if __name__ == "__main__":
    print("P47 at 98c3f2f0. Synthetic networks and ideal one-particle detector sector.")
    for m in (17, 33, 65, 129):
        audit(m)
    thresholds = [detector(m) for m in (16, 64, 256, 1024)]
    print("Graph identities, controls and probability expressions PASS")
    print("P47 including frozen thresholds", verdict(all(thresholds)))
