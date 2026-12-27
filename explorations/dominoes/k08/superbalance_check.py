"""Check the counterexample in arXiv:2611.21726 to "every non-redundant holographic
entropy inequality except subadditivity is superbalanced" (arXiv:2002.04558).
Whole-number arithmetic. The inequality, map and graph are copied from the paper."""
from itertools import combinations, product

L = [(5, "ACDE"), (4, "BCDF"), (4, "BCEG"), (5, "ACFG")]
R = [(4, "B"), (2, "ADE"), (3, "ACEF"), (2, "BCDEF"), (1, "ACDG"), (2, "AFG"), (2, "BCEFG")]
F = """0000 0000000000000000 0001 0000001100001110 1000 0000111101000000 1001 0000111110011100
0100 0000000001100011 0101 0000001111101111 1100 0000110001110000 1101 0000101111111000
0010 0000000001100011 0011 0000000000011111 1010 0000111111100011 1011 0000101110011011
0110 1111000001100011 0111 0000000001101011 1110 0000100001100011 1111 0000001111110011""".split()
f = dict(zip(F[::2], F[1::2]))
Rbits = [t for c, t in R for _ in range(c)]
bad = [(x, y) for x, y in combinations(f, 2)
       if sum(c * (a != b) for (c, _), a, b in zip(L, x, y)) < sum(a != b for a, b in zip(f[x], f[y]))]
bdy = [X for X in "ABCDEFGO"
       if f["".join(str(int(X in t)) for _, t in L)] != "".join(str(int(X in t)) for t in Rbits)]
print("strings:", len(f), " contraction failures:", len(bad), " boundary failures:", bdy)

E = [("u1", "v13", 1), ("v13", "u3", 1), ("u3", "v23", 1), ("v23", "u2", 1), ("u2", "v24", 1), ("v24", "u4", 1),
     ("u4", "v14", 1), ("v14", "u1", 1), ("u1", "v12", 1), ("v12", "u2", 1), ("u1", "w1", 1), ("u2", "w2", 1)]
E += [("u1", "A", 2), ("u2", "A", 2), ("u3", "A", 1), ("u4", "A", 1), ("u3", "C", 1), ("u4", "C", 1)]
E += [(v, "B", 1) for v in ("v13", "v14", "v12", "v23", "v24")]
E += [("v13", "D", 1), ("w1", "D", 1), ("v14", "E", 1), ("w1", "E", 1), ("v23", "F", 1), ("w2", "F", 1),
      ("v24", "G", 1), ("w2", "G", 1), ("v12", "O", 1), ("w1", "O", 1), ("w2", "O", 1)]
bulk = ["u1", "u2", "u3", "u4", "v13", "v14", "v23", "v24", "v12", "w1", "w2"]

def S(region):
    best = 10**9
    for bits in product((0, 1), repeat=len(bulk)):
        side = dict(zip(bulk, bits)); side.update({X: int(X in region) for X in "ABCDEFGO"})
        best = min(best, sum(w for a, b, w in E if side[a] != side[b]))
    return best

val = lambda s: sum(c * s(t) for c, t in L) - sum(c * s(t) for c, t in R)
print("left minus right on the graph:", val(S), " I(A:B):", S("A") + S("B") - S("AB"))
pairs = {X + Y: val(lambda t: int((X in t) != (Y in t))) for X, Y in combinations("ABCDEFGO", 2)}
print("Bell pairs where it isn't balanced:", {k: v for k, v in pairs.items() if v})
