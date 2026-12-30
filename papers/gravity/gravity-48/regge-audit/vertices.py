from itertools import product, permutations
from collections import Counter
from fractions import Fraction as F
from math import prod


# z_i = i, p_i = 10+i. Last leg of cubic is off shell.
def EH(n):
    out = Counter()
    for perm in permutations(range(n)):
        i, j, *rest = perm
        for u, w in product(range(3), repeat=2):
            slots = [i] * 3 + [j] * 3
            slots[u] = 10 + i
            slots[3 + w] = 10 + j
            # Gamma^a_bc Gamma^d_ef: contract (bf,ae,dc) or (ef,ab,dc)
            for sign, links in [
                (1, [(1, 5), (0, 4), (3, 2)]),
                (-1, [(4, 5), (0, 1), (3, 2)]),
            ]:
                for choices in product(range(4), repeat=n - 2):
                    if sorted(choices) != list(choices):
                        continue
                    chains = [[slots[a], slots[b]] for a, b in links]
                    det = []
                    for h, c in zip(rest, choices):
                        if c == 3:
                            det.append(h)
                        else:
                            chains[c].insert(-1, h)
                    coef = F(
                        -sign * (-1) ** ((u == 0) + (w == 0) + len(rest) - len(det)), 4
                    )
                    pairs = [
                        (a, b) for chain in chains for a, b in zip(chain, chain[1:])
                    ]
                    if len(det) == 1:
                        pairs.append((det[0], det[0]))
                        coef /= 2
                    if len(det) == 2:
                        pairs.extend([tuple(det)] * 2)
                        coef *= -F(1, 4)  # tr h vanishes
                    if any(
                        a % 10 == b % 10
                        and min(a, b) < 10
                        and not (n == 3 and a % 10 == 2)
                        for a, b in pairs
                    ):
                        continue
                    out[tuple(sorted(tuple(sorted(p)) for p in pairs))] += coef
    return {k: v for k, v in out.items() if v}


def current():
    # eliminate third incoming momentum and enforce the external mass shells
    import sympy as sy

    A, B, Z, L = sy.symbols("A B Z L")  # z1.p2,z2.p1,z1.z2,p1.p2
    I, J, P, Q, V = sy.symbols("I J P Q V")  # v.z1,v.z2,v.p1,v.p2,v.v
    d = {
        (0, 1): Z,
        (0, 2): I,
        (0, 11): A,
        (1, 2): J,
        (1, 10): B,
        (2, 2): V,
        (2, 10): P,
        (2, 11): Q,
        (10, 10): -1,
        (11, 11): -1,
        (10, 11): L,
    }

    def dot(i, j):
        if j == 12:
            return -dot(*sorted([i, 10])) - dot(*sorted([i, 11]))
        return d.get((i, j), 0)

    f = sy.expand(sum(v * prod(dot(i, j) for i, j in k) for k, v in EH(3).items()))
    g = f + Z * I * J - Z**2 * V / 4
    print("EH current", f, "\nGHH", g)
    assert (
        sy.expand(
            (
                A * sy.diff(g, I)
                + B * sy.diff(g, J)
                + (L - 1) * (sy.diff(g, P) + sy.diff(g, Q))
                + 2 * (P + Q) * sy.diff(g, V)
            )
        )
        == 0
    )
    print("on-shell", sy.factor(g.subs({L: 1, V: 0, Q: -P})))
    return sy.Poly(f, I, J, P, Q, V, A, B, Z, L)


if __name__ == "__main__":
    print(EH(2), len(EH(3)), len(EH(4)))
    current()
