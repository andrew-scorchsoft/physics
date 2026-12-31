"""Exact algebra checks of the soft NSNS polarisation and MV auxiliary contractions."""
from itertools import product
from sympy import I, Matrix, eye, sqrt, simplify, zeros, diag

basis = [eye(10)[:, i] for i in range(10)]
q = basis[4] + I * basis[5]
ell = (basis[4] - I * basis[5]) / 2
assert q.dot(q) == ell.dot(ell) == 0
assert q.dot(ell) == 1
E = eye(10) - q * ell.T - ell * q.T
assert E == E.T and E.trace() == 8
assert E * q == zeros(10, 1)
assert E * ell == zeros(10, 1)
for gluing in [-eye(10), diag(*([1]*4 + [-1]*6))]:
    P = E * gluing
    assert P == P.T
    # Both ND chirality choices, and arbitrary signs on the DD planes.
    for orientation in product([1, -1], repeat=5):
        plus = Matrix.hstack(*[(basis[2*r] + I * orientation[r] * basis[2*r+1])/sqrt(2)
                                for r in range(5)])
        minus = plus.conjugate()
        pp = (plus.T * P * plus).applyfunc(simplify)
        mm = (minus.T * P * minus).applyfunc(simplify)
        G0 = simplify((minus.T * P * plus).trace() - (plus.T * P * minus).trace())
        assert pp == zeros(5) and mm == zeros(5) and G0 == 0
        assert pp - pp.T == mm - mm.T == zeros(5)

print("Physical soft polarisation and all 64 gluing/current sign tests passed.")
