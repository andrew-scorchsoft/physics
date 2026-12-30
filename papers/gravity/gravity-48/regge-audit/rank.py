import itertools as it, re, numpy as np
from collections import Counter
from math import prod
from fractions import Fraction as F

s = open("cells").read()
A = ["12", "21", "31", "41", "14", "24", "34", "42"]
B = ["".join(p) for p in it.combinations("1234", 2)]
names = ["A" + str(i + 1) for i in range(8)] + ["B" + b for b in B]


def mono(st):
    return sorted(
        sum(
            (
                [x] * (2 if y else 1)
                for x, y in re.findall("(A[1-8]|B[1-4][1-4])(2?)", st)
            ),
            [],
        )
    )


tr = {}
for ab, raw in re.findall(r"tr(\d\d):=\{([^}]+)\}", s):
    rules = dict(t.strip().replace(" ", "").split("->") for t in raw.split(","))

    def flip(x):
        return x.translate(str.maketrans(ab, ab[::-1]))

    M = []
    for n in names:
        v = [0] * 14
        for sign, w in re.findall("([-+]?)(A.|B..)", rules.get(n, n)):
            v[names.index(w)] = -1 if sign == "-" else 1
        test = [0] * 14
        if n[0] == "A":
            i, j = flip(A[names.index(n)])
            if i + j in A:
                test[A.index(i + j)] = 1
            else:
                test[int(i) - 1] = test[int(i) + 3] = -1
        else:
            test[8 + B.index("".join(sorted(flip(n[1:]))))] = 1
        assert v == test, (ab, n, v, test)
        M.append(v)
    tr[ab] = np.array(M)
assert len(tr) == 6
T = [np.eye(14, dtype=int)] + [
    tr[i] @ tr[j] for i, j in [("12", "34"), ("13", "24"), ("14", "23")]
]
# Test the notebook's expanded trace substitutions by converting back to dotted monomials
checked = set()
for line in s.splitlines():
    if "aaaaux=aaaaux+a" not in line:
        continue
    for l, r in re.findall(r"([AB][AB0-9 ]*)->Tr\[(.*?)\](?=/\.|,|\})", line):
        v = []
        for r in r.split("]*Tr["):
            e = "".join(re.findall(r"e(\d)aux", r))
            p = "".join(re.findall(r"p(\d)a", r))
            if not p:
                e += e[0]
            v += ["B" + "".join(sorted(x + y)) for x, y in zip(e, e[1:])]
            if p:
                v += ["A" + str(A.index(x + y) + 1) for x, y in zip(e[0] + e[-1], p)]
        assert mono(l) == sorted(v), (l, r, v)
        checked.add(tuple(mono(l)))
assert len(checked) == 168
print("distinct trace patterns checked", len(checked))


def seeds():
    for nb in range(4, -1, -1):
        for bb in it.combinations_with_replacement(range(8, 14), nb):
            occ = Counter("".join(B[i - 8] for i in bb))
            if max(occ.values(), default=0) > 2:
                continue
            for aa in it.product(
                *(
                    it.combinations_with_replacement((i, i + 4), 2 - occ[str(i + 1)])
                    for i in range(4)
                )
            ):
                yield tuple(sorted(sum(aa, ()) + bb))


S = list(seeds())
idx = {x: i for i, x in enumerate(S)}


def sym(x):
    c = Counter()
    for g in T:
        for ab in it.product(*(np.flatnonzero(g[a]) for a in x)):
            c[idx[tuple(sorted(ab))]] += int(prod(g[a, b] for a, b in zip(x, ab)))
    return {k: v for k, v in c.items() if v}


basis = []
piv = {}
for x in S:
    c = sym(x)
    d = c.copy()
    while d:
        k = min(d)
        if k not in piv:
            piv[k] = {j: F(v, d[k]) for j, v in d.items()}
            basis.append((x, c))
            break
        a = d[k]
        for j, v in piv[k].items():
            d[j] = d.get(j, 0) - a * v
            if not d[j]:
                del d[j]
print(
    "seed and invariant counts",
    *[Counter(2 * len(x) - 8 for x in L) for L in (S, [x for x, c in basis])]
)
# Verify every connected component is covered by a trace rule
for x in S:
    pieces = [names[i] for i in x]
    while pieces:
        z = next(k for k in checked if not Counter(k) - Counter(pieces))
        for a in z:
            pieces.remove(a)


def data(E, K, m, c, h, d, sgn):
    # E,K,m integer Pythagorean triple; cos=c/d, sin=h/d; all momenta scaled by d, z by md
    assert E * E == K * K + m * m and c * c + h * h == d * d
    P = []
    Z = []
    for a, b in [(0, d), (0, -d), (h, c), (-h, -c)]:
        P.append([E * d, K * a, 0, K * b])
        Z.append(
            [
                [
                    (2 * r * K * d),
                    (1 - r * r) * m * b + 2 * r * E * a,
                    (1 + r * r) * m * d,
                    -(1 - r * r) * m * a + 2 * r * E * b,
                ]
                for r in range(-2, 3)
            ]
        )
    P = np.array(P, dtype=object)
    P[3] *= sgn
    Z = np.array(Z, dtype=object)
    eta = np.array([-1, 1, -1, 1])  # i absorbed into normal
    V = []
    for w in A + B:
        i, j = [int(x) - 1 for x in w]
        if len(V) < 8:
            q = (Z[i] * eta) @ P[j]
            axes = [i]
        else:
            q = (Z[i] * eta) @ Z[j].T
            axes = [i, j]
        V.append(
            np.broadcast_to(
                q.reshape([5 if k in axes else 1 for k in range(4)]), (5,) * 4
            ).flatten()
        )
    D = [prod(V[k] for k in x) for x in S]
    return np.stack(
        [sum(D[k] * v for k, v in coeff.items()) for x, coeff in basis], axis=1
    )


def rref(mat, p):
    M = np.array(mat % p, dtype=np.int64)
    i = 0
    for j in range(M.shape[1]):
        a = np.flatnonzero(M[i:, j])
        if not len(a):
            continue
        M[[i, i + a[0]]] = M[[i + a[0], i]]
        M[i] = M[i] * pow(int(M[i, j]), -1, p) % p
        M[i + 1 :, j:] = (M[i + 1 :, j:] - M[i + 1 :, j, None] * M[i, j:]) % p
        i += 1
    return i


if __name__ == "__main__":
    for pars in [(5, 4, 3, 3, 4, 5), (13, 12, 5, -5, 12, 13), (17, 8, 15, 8, 15, 17)]:
        for sign in (1, -1):
            D = data(*pars, sign)
            print(pars, sign, [rref(D, p) for p in (1000003, 1000033)])
            if pars[0] == 5:
                try:
                    import flint

                    exact = flint.fmpz_mat(D.tolist()).rank()
                    assert exact == (197 if sign == 1 else 97)
                    print("integer rank", exact)
                except ImportError:
                    pass
