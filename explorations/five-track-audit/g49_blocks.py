"""Standalone G49 algebra checks. No project code imported."""

import numpy as np
from itertools import product

s1 = np.array([[0, 1], [1, 0]])
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.diag([1, -1])
pauli = np.array([s1, s2, s3])
dag = lambda m: m.conj().T
br = lambda x, y: x @ y - y @ x
nn = lambda m: np.vdot(m, m).real


def adhm(a, w):
    # w has spin rows, colour columns. W[c,i,j]=bar w_j tau[c] w_i.
    W = np.einsum("dj,cde,ei->cij", w.conj(), pauli, w)
    P = np.array(
        [
            2j * (br(a[j], a[k]) + br(a[i], a[3]))
            for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
        ]
    )
    M = W + P
    x = a[0] - 1j * a[1]
    y = -a[2] + 1j * a[3]
    I = w[0][:, None]
    J = w[1].conj()[None, :]
    R = br(x, dag(x)) + br(y, dag(y)) + I @ dag(I) - dag(J) @ J
    Z = br(x, y) + I @ J
    return np.array(
        [
            np.max(abs(M[2] - R)),
            np.max(abs(M[0] - 1j * M[1] - 2 * Z)),
            abs(nn(P) - 2 * sum(nn(br(q, r)) for q in a for r in a)),
        ]
    )


rng = np.random.default_rng(49)
errors = []
for _ in range(200):
    a = rng.normal(size=(4, 3)) @ pauli.reshape(3, -1)
    w = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    errors.append(adhm(a.reshape(4, 2, 2), w))
print(
    "200 ADHM tests. Max abs errors real, complex, projection", np.max(errors, axis=0)
)
assert np.max(errors) < 2.0e-11
for j in (1, -1):
    p = np.diag([1, 0])
    q = s1
    I = np.array([[1], [0]])
    J = np.array([[0, j]])
    W = np.einsum(
        "di,cde,ej->cij", np.array([I[:, 0], J[0]]), pauli, np.array([I[:, 0], J[0]])
    )
    C3 = nn(br(p, q)) + sum(nn(x @ I) + nn(x @ dag(J)) for x in (p, q)) + nn(W) / 4
    ER = I @ dag(I) - dag(J) @ J
    EK = p @ I - q @ dag(J)
    ELdag = q @ I + p @ dag(J)
    common = nn(ER) / 4 + nn(EK) + nn(ELdag)
    swy = common + nn(I @ J - br(p, q))
    dhk = common + nn(I @ J + br(p, q))
    print("J sign, C3, SWY auxiliary, DHK relative sign:", j, C3, swy, dhk)
    assert C3 == dhk == 6.5 and swy == 6.5 - 4 * j
for a, b, c, d in [
    (0, 0, 0, 0),
    (1, 1, 0, 0),
    (0, 2, 0, 0),
    (0, 1, 1, 0),
    (0, 1, 0, 1),
]:
    # Relax every spin and colour matching restriction other than class sizes.
    t, D, O, F = 8 - a, 16 - b, 32 - c, 16 - d
    cases = []
    for n, f in product(range(9), range(17)):
        bb = t + n
        ww = D - n + f
        if (O - bb - f) % 2 or (F - ww) % 2 or min(O - bb - f, F - ww) < 0:
            continue
        oo = (O - bb - f) // 2
        ff = (F - ww) // 2
        assert bb + ww + oo + ff == (t + D + O + F) // 2
        assert (D - n + 1) // 2 >= 3
        bare = 11 - 18 - bb + oo
        near = bare + ff
        y = -8 - ww + ff
        far = bare + 6 + y
        assert near <= (-2 if b else -3) and y <= -9 and far <= (-18 if b else -21)
        cases.append((near, y, far))
    print(
        "deleted t,D,O,F",
        a,
        b,
        c,
        d,
        "classes",
        len(cases),
        "worst near, y, far",
        np.max(cases, axis=0),
    )
