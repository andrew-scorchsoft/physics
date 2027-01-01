"""Trace variation and physical conversion in TRACE. Run with python -B."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"d371"))
import check_descent as d  # also runs its graded cyclic-word tests

# Strip traces before the four-charge action. Trace commutators must
# vanish *at each stage*. Use a single commuting scalar copy of c and l.
def central(op, word):
    items = []
    for i, atom in enumerate(word):
        if atom[0] == "D":
            continue
        if atom[0] == "X":
            expansion = d.Q[op][atom]
        else:
            assert atom[0] == "l"
            expansion = d.cyclic(d.Q[op][atom])  # trace kills commutator
        for term, coeff in expansion.items():
            assert len(term) == 1
            a, b = word[:i]+term+word[i+1:]
            reorder = -1 if d.odd(b) and d.odd(a) else 1
            if a > b:
                a, b = b, a
                coeff *= reorder
            assert a != b or reorder == 1
            items.append(((a, b), coeff*(-1)**sum(map(d.odd, word[:i]))))
    return items


def act(seq):
    expr = {(("X", 0, 1),)*2: 1}
    for op in reversed(seq):
        expr = d.collect((w, c*v) for word, c in expr.items()
                         for w, v in central(op, word))
    return expr


expected = {(("D", 0, 0), ("D", 1, 1)): 128, (("D", 0, 1),)*2: -128}
assert act([0, 1, 2, 3]) == act([3, 2, 1, 0]) == expected
assert all(not d.cyclic(op.get(("D", i, j), {}))
           for op in d.Q for i, j in [(0, 0), (0, 1), (1, 1)])

t1, t2, t3 = (sp.Matrix(v) for v in ([[0, 1], [1, 0]],
                                       [[0, -sp.I], [sp.I, 0]],
                                       [[1, 0], [0, -1]]))
e = sp.I*t2
kron = sp.kronecker_product
S = [kron(e, sp.eye(2)), kron(t3, e), kron(t1, e),
     sp.I*kron(e, t1), sp.I*kron(sp.eye(2), e), sp.I*kron(e, t3)]
x = sp.symbols('x1:7')
z = sum((s*a for s, a in zip(S, x)), sp.zeros(4))
assert sp.expand(z[0, 1]*z[2, 3]) == -x[1]**2-x[4]**2
assert -4*Q(-2, 6)*2 == Q(8, 3)

for j in range(4):
    assert Q(3, 2)+2+Q(j, 2) < 6 and 2+Q(3-j, 2) < 14
for j in range(5):
    assert 2+Q(j, 2) < 6 and 2+Q(4-j, 2) < 14

# Heat kernel and tilt. Work with r squared to avoid any branch.
C, k, r, y, alpha = sp.symbols('C k r y alpha', positive=True)
variance = 8*k*C
heat = variance**(-sp.Rational(3, 2))*sp.exp(-r*r/(2*variance))
laplacian = lambda h: sp.diff(h, r, 2)+2*sp.diff(h, r)/r
assert sp.simplify(sp.diff(heat, C) - 4*k*laplacian(heat)) == 0
assert sp.simplify(sp.diff(heat, C)/heat-(r*r-3*variance)/(16*k*C*C)) == 0
assert sp.simplify(laplacian(r)-2/r) == 0
# Integrate the isotropic radial density against r^j analytically.
def moment(j):
    return (2*variance)**(sp.Rational(j, 2))*sp.gamma(sp.Rational(j+3, 2))/sp.gamma(sp.Rational(3, 2))


assert sp.simplify(moment(3)/moment(1)-32*k*C) == 0
assert sp.simplify(moment(1)/(3*moment(-1))-16*k*C/3) == 0
F = 2*sp.pi**2*alpha*moment(3)/variance**2
H = sp.pi**2*alpha*moment(1)/variance
L = -2*sp.pi**2*alpha*moment(-1)
assert sp.simplify(F-8*H) == sp.simplify(H+L) == 0
assert sp.simplify(H.subs(C, sp.pi**3*y)-alpha/sp.sqrt(k*y)) == 0
print("Central Δ, spin contraction, solitary escape, trace heat kernel and slope ratios passed.")
