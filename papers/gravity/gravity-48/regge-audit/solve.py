from amplitudes import *
import rank, flint as fl, numpy as np
from fractions import Fraction
from functools import reduce as fold
from operator import mul


def contacts():
    out = defaultdict(lambda: zero)
    for w in permutations(range(4)):
        i, j, k, l = w
        dt = dot(i, j) ** 2 * dot(k, l) ** 2
        st = dot(i, j) * dot(j, k) * dot(k, l) * dot(l, i)
        out["dt"] += dt
        out["st"] += st
        out["dt12"] += dt * dot(i + 10, j + 10)
        out["st12"] += st * dot(i + 10, j + 10)
        out["st13"] += st * dot(i + 10, k + 10)
        for a in range(1, 4):
            for q in range(4):
                for n, rest in [
                    (1, dot(j, k) * dot(k, l) * dot(l, j)),
                    (2, dot(k, l) ** 2),
                    (4, 1),
                ]:
                    if q == n - 1:
                        continue
                    out[n, a, q] += (
                        dot(i, 10 + w[a])
                        * dot(w[n - 1], 10 + w[q])
                        * prod(dot(u, v) for u, v in zip(w, w[1:n]))
                        * rest
                    )
    return {k: reduce(v) for k, v in out.items()}


def coeff(f, threshold=-100):
    return {m: int(v) for m, v in f.terms() if 2 * m[0] + m[2] + m[3] > 2 * threshold}


def matrix(cols):
    L = sorted(set().union(*cols))
    return fl.fmpz_mat([[c.get(k, 0) for c in cols] for k in L])


def pivots(U):
    T, r = U.rref()
    return [next(j for j in range(T.ncols()) if T[i, j]) for i in range(r)]


def columns(f, i):
    return [[int(f[j, k]) for k in i] for j in range(f.nrows())]


def constraints(C, pars, sg, p):
    E, K, m, c, h, d = pars
    D = rank.data(*pars, sg)
    # coefficient basis vs evaluation at 5 points in each z
    M = fl.nmod_mat((D % p).tolist(), p)
    x0 = K * K * pow(m * m, -1, p) % p
    b0 = x0 * (d - c) * pow(2 * d, -1, p) % p
    vals = [x0, b0, E * pow(m, -1, p) % p, x0 * h * pow(2 * d, -1, p) % p]
    V = np.array(list(it.product(range(-2, 3), repeat=4)), dtype=np.int64)
    powr = {
        k: np.prod(V ** np.array(k), axis=1) for k in it.product(range(5), repeat=4)
    }

    def vec(f):
        return (
            sum(
                int(v)
                * prod(pow(a, int(e), p) for a, e in zip(vals, t))
                % p
                * powr[t[4:8]]
                for t, v in f.terms()
            )
            % p
        )

    W = fl.nmod_mat(np.stack([vec(f) for f in C.values()], axis=1).tolist(), p)
    J = fl.nmod_mat([a + b for a, b in zip(M.tolist(), W.tolist())], p)
    # eliminate contact structure columns against physical contact terms
    U, r = J.rref()
    r0 = M.rank()
    rest = columns(U, range(M.ncols(), J.ncols()))[r0:r]
    print(
        "sign",
        sg,
        "rank",
        r0,
        "physical rank at point",
        W.rank(),
        "extra rank",
        r - r0,
        "missed",
        sum(any(row[i] for row in rest) for i in range(32)),
    )
    return rest


p = 1000003
C = contacts()
B = matrix([coeff(f) for f in C.values()])
print("contact global rank", B.rank())
bad = constraints(C, (5, 4, 3, 3, 4, 5), 1, p) + constraints(
    C, (13, 12, 5, -5, 12, 13), 1, p
)
assert not constraints(C, (5, 4, 3, 3, 4, 5), -1, p)
assert not constraints(C, (13, 12, 5, -5, 12, 13), -1, p)
results = {kind: exchange(kind) for kind in ["nb", "nbraw", "square", "mass", "massNB"]}
for k, (f, d) in results.items():
    report(f, d, k)
dg = results["nb"][1]
dh = results["mass"][1]
den = dg * dh
cols = [coeff(f * den, 10) for f in C.values()]


def check(kinds):
    J = matrix(
        cols + [coeff(n * (den / d), 10) for n, d in [results[k] for k in kinds]]
    )
    nc = len(cols)
    comp = J.tolist()
    red = fl.nmod_mat(comp + [list(row) + [0] * len(kinds) for row in bad], p)
    print(
        "growth",
        kinds,
        "rank base",
        matrix(cols).rank(),
        "augmented",
        J.rank(),
        "bad pivot cols",
        pivots(red),
    )
    for M in [fl.nmod_mat(comp, p), red]:
        U, r = M.rref()
        for i in range(r):
            if not any(U[i, j] for j in range(nc)):
                print(
                    "exchange constraint", [int(U[i, j]) for j in range(nc, M.ncols())]
                )
    if len(kinds) == 1 and J.rank() == matrix(cols).rank():
        T, d, r = J.rref()
        sol = {}
        for i in range(r):
            j = next(j for j in range(nc) if T[i, j])
            if T[i, nc]:
                sol[list(C)[j]] = Fraction(-int(T[i, nc]), int(d) * 192)
        print("real solution for unit F squared exchange", sol)


for k in ["square", "nb", "nbraw"]:
    check([k])
check(["nb", "mass"])
check(["nb", "massNB"])
# Verify explicitly the contact shift induced by adding qq B^2 / 4
shift = zero
for i, j, k, l in channels:
    L = 2 * (dot(i + 10, j + 10) - 1)
    shift += 8 * L * (4 + 2 * L + L**2) * dot(i, j) ** 2 * dot(k, l) ** 2
assert results["massNB"][0] - results["mass"][0] == reduce(shift) * dh
print("Massive longitudinal shift verified exactly.")
# Verify the explicit real contact completions for the two massless prescriptions.
for k, dt, ds in [("square", -3, -1), ("nb", -4, -4)]:
    v, d = results[k]
    a = (
        dt * C["dt"]
        + ds * C["dt12"]
        + 32 * C["st12"]
        + 16 * C[2, 1, 0]
        - 32 * C[4, 1, 0]
        + 32 * C[1, 1, 1]
        - 32 * C[4, 1, 1]
        + 64 * C[4, 2, 0]
    )
    res = report(2 * v + 3 * a * d, d, "completed " + k)
    assert max(res.values()) == 4
