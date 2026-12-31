"""D375. Degree-eight mixed six-point contact on the parallel-null slice.

The selected bulk orientation has spectator top on leg 5, empty on leg 6.
The unweighted active seed has multiplicities (2,2,2,2,4,0).  Each brane
leg is Lambda^2(4) = 6. The invariant tensors of four SO(6) vectors are the
three metric pairings, and Bose symmetry leaves their sum. No momentum
spinors remain after the eight Q and eight Qbar factors. This checks that
projection only, with no assumption about the inhomogeneous physical soft
source. Component signs are in flavour-major exterior order as in D376.
"""
from fractions import Fraction
from itertools import combinations, permutations

flavours = range(4)
branes = range(4)
legs = range(6)
pairings = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))


def variable(i, r):
    return 1 << (6*r + i)


def sign(mask, bit):
    return (-1)**((mask & (bit-1)).bit_count())


def exterior(word):
    mask, coeff = 0, 1
    for bit in reversed(word):
        assert not mask & bit
        coeff *= sign(mask, bit)
        mask |= bit
    return mask, coeff


def metric(i, j):
    # [x^2 y^2] prod_r (x theta_i^r + y theta_j^r), with no factorials.
    for pair in combinations(flavours, 2):
        yield [variable(i if r in pair else j, r) for r in flavours]


def seed(terms=pairings):
    result = {}
    for i, j, k, l in terms:
        for a in metric(i, j):
            for b in metric(k, l):
                mask, coeff = exterior(a+b+[variable(4, r) for r in flavours])
                result[mask] = result.get(mask, 0) + coeff
    return {m:c for m, c in result.items() if c}


def operate(state, spinors, r, component, create):
    """Apply one left exterior multiplication or one left derivative."""
    result = {}
    for i in legs:
        bit = variable(i, r)
        factor = spinors[i][component]
        if not factor:
            continue
        for m, coeff in state.items():
            if bool(m & bit) == create:
                continue
            result[m ^ bit] = result.get(m ^ bit, 0) + coeff * factor * sign(m, bit)
    return {m:c for m, c in result.items() if c}


def amplitude(L, D, state):
    for a in (0, 1):
        for b in (0, 1):
            assert sum(p[a]*q[b] for p, q in zip(L, D)) == 0
    for r in flavours:
        for component in (1, 0):
            state = operate(state, D, r, component, False)
    for r in flavours:
        for component in (1, 0):
            state = operate(state, L, r, component, True)
    return state


def component(state, pairs):
    mask = sum(variable(i, r) for r, pair in enumerate(pairs) for i in (*pair, 4))
    return state.get(mask, 0)


def bracket(spinors, i, j):
    a, b = spinors[i], spinors[j]
    return a[0]*b[1] - a[1]*b[0]


def complete(L, D):
    # The last two angle spinors are e_1, e_2.
    assert L[-2:] == [(1, 0), (0, 1)]
    return D + [tuple(-sum(L[i][a]*D[i][b] for i in branes) for b in (0, 1))
                for a in (0, 1)]


top = [(0, 1)]*4
hol = [(0, 1)]+[(1, 2)]*3
anti = [(0, 1)]*3+[(1, 2)]
LL = [(1, 0), (0, 1), (2, 3), (4, 5), (0, 0), (0, 0)]
DD = [(-14, -20), (-18, -26), (1, 2), (3, 4), (0, 0), (0, 0)]
L = [(1, 2), (2, -1), (3, 1), (-1, 4), (1, 0), (0, 1)]
D = [(1, -3), (2, 2), (-1, 2), (3, -2)]
Lsoft = [(0, 0)] + L[1:]
Dsoft = [(0, 0)] + D[1:]
K = bracket(LL, 0, 1)**2 * bracket(DD, 2, 3)**2
stu = [bracket(LL, 0, i)*bracket(DD, 0, i) for i in (1, 2, 3)]
target = K * sum(t*t for t in stu)
T = component(amplitude(LL, DD, seed()), top)
S = component(amplitude(Lsoft, complete(Lsoft, D), seed()), hol)
A = component(amplitude(L, complete(L, Dsoft), seed()), anti)


def twoform(L, D, pair):
    """Contract two dotted derivatives and insert two undotted factors.

    Up to a common sign per flavour, seed ij5 to output rs5 gives
    <rs>[ij] + v_i[j5] - v_j[i5]. The four signs cancel. Index 4 is leg 5.
    """
    r, s = pair
    v = [0]*4
    v[r] = bracket(L, s, 4)
    v[s] = -bracket(L, r, 4)
    return {(i, j): bracket(L, r, s)*bracket(D, i, j)
            + v[i]*bracket(D, j, 4) - v[j]*bracket(D, i, 4)
            for i, j in combinations(branes, 2)}


def quartic(w):
    """For four equal flavour blocks set X=w12 w34, Y=w13 w24, Z=w14 w23.

    Product of the two metrics for pairing 12|34 has 6 assignments each
    with coinciding or disjoint two-flavour sets and 24 with one overlap.
    This gives 6(Y^2+Z^2+4YZ); the other pairings permute the signed entries.
    Their sum is 24(X^2+Y^2+Z^2)-12(X-Y+Z)^2. Schouten kills the last term
    even for a linear combination of the twoforms at fixed kinematics:
    every summand is in [ij] plus v wedge [i5], sharing one common factor.
    """
    x, y, z = [w[i, j]*w[k, l] for i, j, k, l in pairings]
    assert x-y+z == 0
    return 24*(x*x+y*y+z*z)


def polarise(L, D, out):
    """Extract the multilinear form by inclusion-exclusion over four slots."""
    blocks = [twoform(L, D, pair) for pair in out]
    value = 0
    for n in range(1, 5):
        for subset in combinations(blocks, n):
            w = {ij: sum(b[ij] for b in subset) for ij in blocks[0]}
            value += (-1)**n * quartic(w)
    assert value % 24 == 0
    return value // 24


assert T == polarise(LL, DD, top) == 24*target == 95232
assert S == polarise(Lsoft, complete(Lsoft, D), hol) == -2471040
assert A == polarise(L, complete(L, Dsoft), anti) == 3483648
assert Fraction(T, S) == Fraction(-248, 6435)


# Each metric pairing has a monomial absent from the other two. Brane
# permutations act transitively, preserving the signs of the even pairs.
raw = [set(seed([p])) for p in pairings]
for a, b, c in permutations(raw):
    assert a - (b | c)
assert all(seed([p]) in [seed([q]) for q in pairings] for p in permutations(branes))
print("p8 parallel mixed scalar seed: 3 metric pairings, 1 Bose singlet")
print("Double-soft T =", T, "= 24 K (s^2+t^2+u^2), K =", K, "s,t,u =", stu)
print("Goldstino S0 =", S, "S30 =", A, "T/S0 =", Fraction(T, S))
