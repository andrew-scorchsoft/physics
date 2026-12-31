"""OpenAI Codex. Exact exterior-algebra tests of the mixed p^10 D-term.

Conventions of Lin et al. (1503.02077), section 2. Variables are zero-based
in code. At zero bulk momentum both bulk spinors vanish, so the two mixed
scalar orientations each leave one copy of the same brane calculation.
Run with Python 3 and SymPy, without -O.
"""
from itertools import permutations, product
from sympy.polys.rings import ring
from sympy.polys.domains import ZZ

legs = range(4)
orders = tuple(permutations(legs))
charges = tuple(product(range(2), legs))  # (dotted index, SU(4) index)


def bracket(z, i, j):
    return z[i][0]*z[j][1] - z[i][1]*z[j][0]


def X(i, k, special):
    # One term of [a b^3] prod_I (a theta_iI + b theta_kI), in written order.
    return tuple((i if r == special else k, r) for r in legs)


def contract(word, z):
    # Ordered product of eight left derivatives, rightmost acting first.
    # Preserve the original word order. Removing slot n contributes (-1)^n.
    poly = {word: 1}
    for alpha, r in reversed(charges):
        out = {}
        for mon, coeff in poly.items():
            for n, (leg, index) in enumerate(mon):
                if index != r:
                    continue
                rest = mon[:n] + mon[n+1:]
                out[rest] = out.get(rest, 0) + (-1)**n * coeff * z[leg][alpha]
        poly = out
    return poly[()]


def extraction(z, i, j, k, l):
    return sum(contract(X(i, k, a) + X(j, l, b), z)
               for a, b in product(legs, repeat=2))


def sign(word):
    return (-1)**sum(u > v for a, u in enumerate(word) for v in word[a+1:])


def seed_checks():
    # CPT sends each theta to a left derivative on the top form and
    # exchanges angle and square brackets. Both bulk volumes have even degree.
    top = tuple(product(legs, legs))
    for i, j, k, l in orders:
        for a, b in product(legs, repeat=2):
            word = X(i, k, a) + X(j, l, b)
            for leg in legs:
                n = sum(h == leg for h, _ in word)
                spin = -1 if leg in (i, j) else 1
                assert spin - n == -2
                # m Qbar derivatives and h Q insertions on the leg.
                # Each supplies another spinor of that leg.
                for m in range(n+1):
                    h = 2 - (n-m)
                    if h >= 0:
                        assert 1 + m + h >= 2 and spin - m + h == 0
            rem, phase = list(top), 1
            for x in reversed(word):
                phase *= (-1)**rem.index(x)
                rem.remove(x)
            dual = X(k, i, a) + X(l, j, b)
            assert tuple(rem) == tuple(sorted(dual)) and phase == sign(dual)
    print('PASS 384 seed words: weights, brane scalar soft power, CPT complement')


def check():
    seed_checks()
    # Free spinors, without momentum conservation, in the polynomial ring over Z.
    R, *v = ring('x0,x1,x2,x3,x4,x5,x6,x7,y0,y1,y2,y3,y4,y5,y6,y7', ZZ)
    L, D = [list(zip(w[::2], w[1::2])) for w in (v[:8], v[8:])]
    total = reduced = R.zero
    for i, j, k, l in orders:
        b, d, a = bracket(D, i, j), bracket(D, k, l), bracket(L, k, l)
        q = extraction(D, i, j, k, l)
        assert q == 4*b*d**3 + 12*bracket(D, i, l)*bracket(D, k, j)*d**2
        total += b*a*q
        reduced += 10*(b*d)**2*a*d
    assert total == reduced and total
    print('PASS free spinors: all 24 signed extractions, Schouten factor +10')

    # Dense four-point chart. L1,L2 and D3,D4 are independent pairs.
    R, a, b, c, d, x, y, z, w, e, f, g, h = ring('a,b,c,d,x,y,z,w,e,f,g,h', ZZ)
    def pair(i, j, u, v):
        return tuple(i*r + j*s for r, s in zip(u, v))
    A, B, C, E = (x, y), (z, w), (e, f), (g, h)
    L = [A, B, pair(a, b, A, B), pair(c, d, A, B)]
    D = [pair(-a, -c, C, E), pair(-b, -d, C, E), C, E]
    for alpha, beta in product(range(2), repeat=2):
        assert not sum(L[i][alpha]*D[i][beta] for i in legs)
    s, t, u = [bracket(L, 0, i)*bracket(D, 0, i) for i in (1, 2, 3)]
    assert not (s+t+u) and s*t*u
    soft = sum(bracket(D, i, j)*bracket(L, k, l)*extraction(D, i, j, k, l)
               for i, j, k, l in orders)
    angle, square = bracket(L, 0, 1), bracket(D, 2, 3)
    assert angle**2 * soft == 240 * square**2 * s*t*u
    # Coefficient of theta_1^4 theta_2^4 in delta^8(Q), by transpose.
    photon = contract(tuple(product((0, 1), legs)), L)
    assert photon == angle**4
    assert photon*soft == 240*angle**2*square**2*s*t*u
    print('PASS momentum-conserving chart: each mixed scalar orientation')
    print('theta_1^4 theta_2^4 component = +240 <12>^2 [34]^2 stu, nonzero')


if __name__ == '__main__':
    check()
