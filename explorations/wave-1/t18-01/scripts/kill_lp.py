"""The kill test: is there a causal classical model for exact quantum data at
three time steps with two kicks? See LOG.md for the outcome fixed in advance.
HiGHS proposes; exact rational arithmetic decides."""
import itertools, random
import numpy as np
from scipy.optimize import linprog
from exact import *


def rows(q, fourth=False):
    """List of (function on atoms (x, D), target)."""
    out = []
    for a in itertools.product(range(4), repeat=3):
        if sum(a) <= 3:
            idx = [i for i in range(3) for _ in range(a[i])]
            t = [Fr(1), None, None, None]
            val = Fr(1) if not idx else q['mu'][idx[0]] if len(idx) == 1 else \
                q['M2'][tuple(idx)] if len(idx) == 2 else q['M3'][tuple(idx)]
            out.append((lambda x, D, a=a: x[0]**a[0] * x[1]**a[1] * x[2]**a[2], val))
    if fourth:
        for i in range(3):
            out.append((lambda x, D, i=i: x[i]**4, q['M4'][i]))
    # response of t to a kick at s<t is  i[A_t,B_s] = -bracket(A_t,B_s)
    slot = {(1, 0): 0, (2, 0): 1, (2, 1): 2}
    def dd(D, t, s): return D[slot[t, s]] if t > s else 0
    for s in (0, 1):
        for t in range(s + 1, 3):
            out.append((lambda x, D, t=t, s=s: dd(D, t, s), -q['Om'][t, s]))
        for t in range(3):
            for u in range(t, 3):
                if u > s:
                    val = -(q['K'][t, s, u] if t > s else 0) - q['K'][u, s, t]
                    out.append((lambda x, D, t=t, u=u, s=s:
                                dd(D, t, s) * x[u] + x[t] * dd(D, u, s), val))
    return out


def test(q, grid=(-6, -3, -2, -1, 0, 1, 2, 3, 6), M=4, fourth=False, seed=0, whiten=False):
    """whiten=True puts the grid along the natural axes of the covariance matrix
    (rational approximation to its Cholesky factor). Any atoms are allowed, so
    this only makes a given grid size go further."""
    R = rows(q, fourth)
    pts = list(itertools.product(grid, repeat=3))
    if whiten:
        ch = np.linalg.cholesky(np.array(cov(q), float))
        ch = [[Fr(float(v)).limit_denominator(64) for v in r] for r in ch]
        m = [v.limit_denominator(64) for v in q['mu']]
        pts = [tuple(m[i] + sum(ch[i][j] * z[j] for j in range(3)) for i in range(3)) for z in pts]
    atoms = [(x, D) for x in pts for D in itertools.product((-M, M), repeat=3)]
    A = [[f(x, D) for x, D in atoms] for f, _ in R]
    b = [v for _, v in R]
    Af, bf = np.array(A, float), np.array([float(v) for v in b])
    sc = np.abs(Af).max(axis=1)
    c = np.random.default_rng(seed).random(len(atoms)) + 1e-3 * (Af**2 / sc[:, None]**2).sum(0)
    # orthogonalise the equations first: same solutions, far better conditioned
    Q, T = np.linalg.qr((Af / sc[:, None]).T)
    bq = np.linalg.solve(T.T, bf / sc)
    k = np.sqrt(len(atoms))
    r = linprog(c, A_eq=Q.T * k, b_eq=bq * k, method='highs-ds')
    if r.status == 0:
        S = [i for i in range(len(atoms)) if r.x[i] > 1e-11]
        w = solve([[A[k][i] for i in S] for k in range(len(b))], b)
        if w is not None and all(v >= 0 for v in w):
            assert all(sum(A[k][i] * v for i, v in zip(S, w)) == b[k] for k in range(len(b)))
            return 'FEASIBLE', len(S)
        return 'UNDECIDED', None
    # Farkas: y.A <= -eta on every atom but y.b > 0
    n = len(b)
    eta = 1e-3
    r = linprog(-bf / sc, A_ub=(Af / sc[:, None]).T, b_ub=-eta * np.ones(len(atoms)),
                bounds=[(-1e3, 1e3)] * n, method='highs-ds')
    y = [Fr(float(v)).limit_denominator(10**7) / Fr(float(s)) for v, s in zip(r.x, sc)]
    yb = sum(u * v for u, v in zip(y, b))
    worst = max(sum(y[k] * A[k][i] for k in range(n)) for i in range(len(atoms)))
    return ('INFEASIBLE' if yb > 0 and worst <= 0 else 'UNDECIDED'), float(yb)


def ladder(q):
    """Enlarge the response bound and the grid until a model is found."""
    g, G = (-6, -3, -2, -1, 0, 1, 2, 3, 6), (-40, -10, -4, -2, -1, 0, 1, 2, 4, 10, 40)
    for grid, M, seed in ((g, 4, 0), (g, 40, 0), (G, 40, 0), (g, 40, 1), (g, 40, 2)):
        r = test(q, grid, M, seed=seed, whiten=True)
        if r[0] == 'FEASIBLE':
            break
    return r


def zero_noise_qubit():
    """State |0>. Readings X, (1-Z)/2, X. The middle one is always 0."""
    X, P = cm([[0, 1], [1, 0]]), cm([[0, 0], [0, 1]])
    return cm([[1, 0], [0, 0]]), [X, P, X]


def leggett_garg_qubit():
    """Three +1/-1 readings along non-coplanar directions a1, a2, a3 of a fully
    mixed qubit. a1.a2 + a2.a3 - a1.a3 = 1.224, above the classical limit 1."""
    X = cm([[0, 1], [1, 0]])
    Y, Z = cm([[0, 0], [0, 0]], [[0, -1], [1, 0]]), cm([[1, 0], [0, -1]])
    A = [Fr(4, 5) * X + Fr(3, 5) * Z, Z, Fr(-12, 25) * X + Fr(16, 25) * Y + Fr(3, 5) * Z]
    q = data(cm([[Fr(1, 2), 0], [0, Fr(1, 2)]]), A)
    q['M4'] = [Fr(1)] * 3
    return q


def is_pd(C):
    C = [[C[i][j] for j in range(len(C))] for i in range(len(C))]
    n = len(C)
    for k in range(n):
        if C[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            f = C[i][k] / C[k][k]
            C[i] = [a - f * b for a, b in zip(C[i], C[k])]
    return True


def cov(q):
    n = len(q['mu'])
    return [[q['M2'][i, j] - q['mu'][i] * q['mu'][j] for j in range(n)] for i in range(n)]


def main(ncase=12):
    print('Planted failures (each must be INFEASIBLE)')
    q = data(*random_case(2, 1))
    q['M2'][0, 1] = q['M2'][1, 0] = 5 * (q['M2'][0, 0] + q['M2'][1, 1] + 1)
    res = [test(q)]
    print('  (a) covariance not positive  ', res[-1])
    z = data(*zero_noise_qubit())
    for g in ((-2, -1, 0, 1, 2), (-6, -3, -2, -1, 0, 1, 2, 3, 6)):
        res.append(test(z, grid=g))
        print('  (b) zero-spread qubit, grid to', g[-1], res[-1])
    lg = leggett_garg_qubit()
    for wh in (False, True):
        res.append(test(lg, fourth=True, whiten=wh))
        print('  (c) Leggett-Garg, 4th order, grid', 'whitened' if wh else 'plain   ', res[-1])
    assert all(r[0] == 'INFEASIBLE' for r in res)
    r3 = test(lg, whiten=True)
    print('Same Leggett-Garg qubit, orders 1-3 with responses:', r3)
    assert r3[0] == 'FEASIBLE'
    print('Random quantum data')
    tally = {}
    for name, gen in (('qubit', lambda s: random_case(2, s)), ('qutrit', lambda s: random_case(3, s)),
                      ('Gibbs qutrit', lambda s: thermal_case(s))):
        for s in range(ncase):
            q = data(*gen(100 + s))
            if not is_pd(cov(q)):
                k = (name, 'covariance singular, skipped')
            else:
                k = (name, ladder(q)[0])
            tally[k] = tally.get(k, 0) + 1
    for k, v in tally.items():
        print('  ', *k, v)
    return tally


if __name__ == '__main__':
    main()
