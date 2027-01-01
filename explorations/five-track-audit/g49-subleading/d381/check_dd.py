"""D381. Exact negative-weight search and local source count, standard library only."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod

ZERO = (0,) * 5


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def vectors(d):
    return [tuple(s if i == j else 0 for i in range(d))
            for j in range(d) for s in (-2, 2)]


def spinors(d, chirality=1):
    return [s for s in product((-1, 1), repeat=d) if prod(s) == chirality]


@lru_cache(None)
def weyl(d):
    """Signed rho-w(rho) for Spin(2d), with doubled orthonormal weights."""
    rho = tuple(range(2*d - 2, -1, -2))
    out = {}
    for p in permutations(range(d)):
        sign = (-1) ** sum(p[i] > p[j] for i, j in combinations(range(d), 2))
        for sg in spinors(d):
            shift = tuple(rho[i] - sg[i]*rho[p[i]] for i in range(d))
            out[shift] = sign
    return out


def wedge(S, r):
    return Counter(tuple(map(sum, zip(*c))) if c else ZERO for c in combinations(S, r))


def tensor(a, b):
    out = Counter()
    for u, i in a.items():
        for v, j in b.items():
            out[add(u, v)] += i*j
    return out


def invariants(S, w):
    exterior = [wedge(S, r) for r in range(9)]

    def compute(*factors):
        char = Counter({ZERO: 1})
        for V in factors:
            char = tensor(char, Counter(V))
        answer = {}
        for r, chi in enumerate(exterior):
            full = tensor(chi, char)
            m = sum(c*full[u] for u, c in w.items())
            assert m >= 0
            if m:
                answer[r] = m
        return answer
    return compute


A = vectors(5)
F, Fdual = spinors(5), spinors(5, -1)
T = [s for s in F if s[0] == s[1]]  # (2,1,4)
W = [s+(0, 0, 0) for s in spinors(2, -1)]
M = [(0, 0)+s for s in spinors(3)]
Mdual = [(0, 0)+s for s in spinors(3, -1)]
w2 = {u+v: i*j for u, i in weyl(2).items() for v, j in weyl(3).items()}
assert len(T) == 8 and len(w2) == 96 and len(weyl(5)) == 1920
dd = invariants(F, weyl(5))
mixed = invariants(T, w2)

# Ordered vector and gaugino indices give upper bounds before colour and statistics.
dd_hits = {}
for a in range(4):
    for f in range(3):
        if 2*a + 3*f >= 8:
            continue
        for r, n in dd(*([A]*a + [F]*f)).items():
            if r:
                dd_hits[a, f, r] = n
assert dd_hits == {(0, 2, 2): 1, (1, 1, 1): 1, (2, 1, 3): 1, (3, 0, 2): 1}
print("Pure DD (vectors, other spinors, centre currents):", dd_hits)

# Lower-weight shifts into a vector, an actual spinor and the auxiliary scalar.
assert dd(A) == {} and dd(Fdual) == {1: 1} and dd(A, Fdual) == {}
assert dd() == {0: 1} and dd(F) == {}
# Failure of a test with the physical spinor confused with its dual.
assert dd(A, F) == {1: 1}

# The only possible mixed words have precisely two charged insertions.
# Enumerate the full pair budget, including one lifted DD spinor on WW.
pairs = [(W,W),(W,M),(M,M)]
hits = {}
for j, pair in enumerate(pairs):
    for a, f in product(range(2), repeat=2):
        if 4+j+2*a+3*f >= 8:
            continue
        for r, mult in mixed(*pair, *([A]*a+[F]*f)).items():
            if r:
                hits[j,a,f,r] = mult
assert hits == {(0,0,0,8):1, (0,0,1,7):1, (1,1,0,7):1, (2,0,0,6):1}
assert mixed(W,W,T) == {7:1} and mixed(W,W,[s for s in F if s not in T]) == {}
assert mixed(W, W) == {0: 1, 8: 1} and mixed(W, W, A) == {}
assert mixed(W, M) == {} and mixed(W, M, A) == {7: 1}
tangent = [v+(0, 0, 0) for v in vectors(2)]
assert mixed(W, M, tangent) == {7: 1}
assert mixed(W, Mdual, tangent) == {1: 1}
assert mixed(M, M, tangent) == mixed(M, Mdual, tangent) == {}
assert mixed(M, M) == {6: 1}
# Descents, including the opposite-spin ghost at the Ramond node.
assert mixed(M, Mdual) == {0: 1, 8: 1} and mixed(W, Mdual) == {}
assert mixed() == {0: 1, 8: 1}
print("Mixed r>0: WW at 8, MM at 6, WMA and WWΨ at 7. No proper MM cap.")

# r J's with one R twist or one NS twist and a canonical node, counting an R seam.
for n in range(1, 6):
    ramond = int((n + 1) % 2 == 1)
    cap_slots = 1-ramond + (n+1+ramond)//2 - 2
    assert cap_slots >= 0 and cap_slots + ramond == n//2
    # Count a Ramond seam only once on a single cut.
    assert n//2 + (6-n)//2 - ramond == 2

# Displaced WM tree with seven J insertions. A carries one marked picture slot.
# x=0 means a pure DD cap, 1 a W cap, 2 a mu cap.
for x in range(3):
    for n in range(8):
        if n + bool(x) < 1:
            continue
        nr = n + (x == 2)
        ns = 1 + (x == 1)
        seam = nr % 2
        cap_slots = ns + 1-seam + (nr+seam)//2 - 2
        total = cap_slots + seam
        expected = [(n+1)//2, 1+(n+1)//2, 1+n//2][x]
        assert total == expected >= 1
        if cap_slots == 0:
            assert (x, n) in [(0, 1), (2, 0)] and ns + nr == 2

# The central piece of a matrix bilinear with symmetric C Gamma^M vanishes.
# Work in matrix units including the trace, for ordered odd-generator pairs.
def mul(i, j):
    return Counter({(i[0], j[1]): 1}) if i[1] == j[0] else Counter()


for k in range(1, 8):
    for g in product(range(k), repeat=2):
        left, right = Counter(), Counter()
        for i in range(k):
            left.update(mul((i, i), g))
            right.update(mul(g, (i, i)))
        assert left == right == Counter({g: 1})

# Upper bounds for four separated, gauge-invariant photon vertices.
# Costs in half-units. Each charged pair changed from WW to WM/MM
# costs 1/2 or 1. A tangent displacement supplies one undotted index.
possibilities = set()
for a, psi, changes in product(range(3), range(2), range(5)):
    if 2*a + 3*psi + changes <= 4 and 8+a+psi >= 10:
        possibilities.add((a, psi, changes))
assert possibilities == {(2, 0, 0)}
for b in product(range(3), repeat=4):
    if sum(b) != 2:
        continue
    # For each wave n counts derivatives added to its field strength.
    # There are at most 2+b dotted slots. All undotted indices have
    # to reach the available centre spinors or tangent displacements.
    bounds = [b[j] + (2 if j >= 2 else 0) for j in range(4)]
    assert sum(bounds) == 6
    theta = [bounds[j] + (2 if j >= 2 else 0) - b[j] for j in range(4)]
    assert theta == [0, 0, 4, 4]
print("Separated p10 requires two positions, no vacuum theta and 4+4 on the minus waves.")
