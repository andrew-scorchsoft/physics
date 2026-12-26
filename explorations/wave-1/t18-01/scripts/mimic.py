"""Theorem 2, checked exactly: a classical Hamiltonian imitator whose averages and
Poisson brackets equal every quantum 1-, 2- and 3-point function."""
import itertools
import numpy as np
import sympy as sp
from exact import *
from kill_lp import cov, is_pd


def cubes(T, n):
    """Write sum T_ijk l_i l_j l_k as sum c (u.l)^3."""
    out = {}
    def add(u, c):
        lead = next(x for x in u if x)
        if lead < 0:
            u, c = tuple(-x for x in u), -c
        out[u] = out.get(u, 0) + c
    e = lambda i: tuple(int(k == i) for k in range(n))
    comb = lambda *t: tuple(sum(s * e(i)[k] for s, i in t) for k in range(n))
    for i in range(n):
        add(e(i), T[i, i, i])
        for j in range(n):
            if j != i:                       # 3 T_iij x^2 y
                c = 3 * T[i, i, j] / 6
                add(comb((1, i), (1, j)), c); add(comb((1, i), (-1, j)), -c); add(e(j), -2 * c)
    for i, j, k in itertools.combinations(range(n), 3):   # 6 T_ijk xyz
        c = 6 * T[i, j, k] / 24
        for s, sg in (((1, 1, 1), 1), ((1, 1, -1), -1), ((1, -1, 1), -1), ((-1, 1, 1), -1)):
            add(comb((s[0], i), (s[1], j), (s[2], k)), sg * c)
    return [(u, c) for u, c in out.items() if c]


def ldl(C):
    n = len(C)
    C = [list(r) for r in C]
    L, D = [[Fr(int(i == j)) for j in range(n)] for i in range(n)], []
    for k in range(n):
        D.append(C[k][k])
        for i in range(k + 1, n):
            f = L[i][k] = C[i][k] / C[k][k]
            C[i] = [a - f * b for a, b in zip(C[i], C[k])]
    return L, D


def noise(q):
    """Finite, exact, rational: W = sum_m Y_m u_m with independent Y_m.
    Returns [(u, [(value, prob), ...])]. Mean 0, covariance and third moments as asked."""
    n = len(q['mu']); mu, M2, M3 = q['mu'], q['M2'], q['M3']
    C = cov(q)
    T = {(i, j, k): M3[i, j, k] - mu[i] * M2[j, k] - mu[j] * M2[i, k] - mu[k] * M2[i, j]
         + 2 * mu[i] * mu[j] * mu[k] for i in range(n) for j in range(n) for k in range(n)}
    cs = cubes(T, n)
    delta = Fr(1)
    while True:
        R = [[C[i][j] - sum(delta * u[i] * u[j] for u, _ in cs) for j in range(n)] for i in range(n)]
        if is_pd(R):
            break
        delta /= 2
    parts = []
    for u, c in cs:                          # rare skewed kicks
        d = c / delta                        # a - b
        S = abs(d) + 2
        while True:
            a, b = (S + d) / 2, (S - d) / 2
            m = delta / S
            if m / a + m / b <= 1:
                break
            S *= 2
        parts.append((u, [(a, m / a), (-b, m / b), (Fr(0), 1 - m / a - m / b)]))
    L, D = ldl(R)
    for k in range(n):
        a = Fr(int(float(D[k])**.5) + 1)
        p = D[k] / (2 * a * a)
        parts.append((tuple(L[i][k] for i in range(n)), [(a, p), (-a, p), (Fr(0), 1 - 2 * p)]))
    for _, Y in parts:
        assert all(p >= 0 for _, p in Y) and sum(p for _, p in Y) == 1
    return C, T, parts


def moments(parts, n):
    """Mean, covariance and third moment of W straight from the atoms."""
    m = lambda Y, k: sum(p * v**k for v, p in Y)
    R = range(n)
    assert all(m(Y, 1) == 0 for _, Y in parts)
    return ({(i, j): sum(m(Y, 2) * u[i] * u[j] for u, Y in parts) for i in R for j in R},
            {(i, j, k): sum(m(Y, 3) * u[i] * u[j] * u[k] for u, Y in parts) for i in R for j in R for k in R})


def build(q):
    """The observables X_i(q,p,W) as sympy polynomials. State: q=p=0, W random."""
    n = len(q['mu']); R = range(n)
    C, T, parts = noise(q)
    Q, P, W = (sp.symbols(f'{s}0:{n}') for s in 'qpw')
    r = lambda x: sp.Rational(x.numerator, x.denominator)
    Ci = inv(C)
    G = {(i, j, l): sum((q['K'][i, j, k] - q['Om'][i, j] * q['mu'][k]) * Ci[k, l] for k in R)
         for i in R for j in R for l in R}
    X = []
    for i in R:
        x = r(q['mu'][i]) + W[i] + P[i]
        for j in R:
            x += r(q['Om'][i, j]) * Q[j] / 2
            x += sum(r(G[i, j, l]) * Q[j] * W[l] for l in R) / 2
            x += sum(r((q['L'][i, j, k] + q['L'][i, k, j]) / 3) * Q[j] * Q[k] for k in R) / 2
        X.append(sp.expand(x))
    return X, Q, P, W, C, T, parts


def pb(f, g, Q, P):
    return sp.expand(sum(sp.diff(f, a) * sp.diff(g, b) - sp.diff(f, b) * sp.diff(g, a) for a, b in zip(Q, P)))


def check(q):
    n = len(q['mu']); R = range(n)
    X, Q, P, W, C, T, parts = build(q)
    c2, c3 = moments(parts, n)
    def mean(f):
        f = sp.Poly(sp.expand(f.subs({v: 0 for v in Q + P})), *W)
        tot = Fr(0)
        for mon, co in f.terms():
            idx = [i for i in R for _ in range(mon[i])]
            m = [Fr(1), Fr(0), None, None][len(idx)] if len(idx) < 2 else c2[tuple(idx)] if len(idx) == 2 else c3[tuple(idx)]
            tot += Fr(int(co.p), int(co.q)) * m
        return tot
    cnt = 0
    B = {(i, j): pb(X[i], X[j], Q, P) for i in R for j in R}
    for i in R:
        assert mean(X[i]) == q['mu'][i]; cnt += 1
        for j in R:
            assert mean(X[i] * X[j]) == q['M2'][i, j]
            assert mean(B[i, j]) == q['Om'][i, j]; cnt += 2
            for k in R:
                assert mean(X[i] * X[j] * X[k]) == q['M3'][i, j, k]
                assert mean(B[i, j] * X[k]) == q['K'][i, j, k]
                assert mean(pb(B[i, j], X[k], Q, P)) == q['L'][i, j, k]; cnt += 3
    return cnt


def kicked(q, rho, A, f=(0.02, 0.013)):
    """Independent route: apply finite kicks, classically by integrating Hamilton's
    equations and in quantum mechanics by exact unitaries, and compare the change
    in the third reading by finite differences. No brackets are used."""
    from scipy.linalg import expm
    d = len(rho) // 2
    c = lambda M: np.array(M[:d, :d], float) + 1j * np.array(M[d:, :d], float)
    r, Aq = c(rho), [c(a) for a in A]
    def quantum(f1, f2, obs):
        # Heisenberg readings already carry the free motion; kick 1 acts first
        U = expm(1j * f2 * Aq[1]) @ expm(1j * f1 * Aq[0])
        H = U.conj().T @ obs @ U
        return np.trace(r @ H).real
    X, Q, P, W, C, T, parts = build(q)
    z = Q + P
    grads = [sp.lambdify(z + W, [-sp.diff(x, b) for b in P] + [sp.diff(x, a) for a in Q], 'numpy') for x in X[:2]]
    val = sp.lambdify(z + W, X[2], 'numpy')
    # atoms of W (product of independent parts), as a weighted list
    at, wt = np.zeros((1, 3)), np.ones(1)
    for u, Y in parts:
        at = np.concatenate([at + float(v) * np.array([float(x) for x in u]) for v, _ in Y])
        wt = np.concatenate([wt * float(p) for _, p in Y])
        if len(wt) > 60000:
            keep = np.random.default_rng(0).choice(len(wt), 60000, p=wt / wt.sum())
            at, wt = at[keep], np.full(60000, 1 / 60000)
    def classical(f1, f2, power=1):
        s = np.zeros((6, len(wt)))
        for g, a in zip(grads, (f1, f2)):     # H = -a X: dq/dt = -a dX/dp, dp/dt = +a dX/dq
            h = a / 8
            F = lambda s: np.array([np.broadcast_to(np.asarray(v, float), wt.shape) for v in g(*s, *at.T)])
            for _ in range(8):
                k1 = F(s); k2 = F(s + h/2*k1); k3 = F(s + h/2*k2); k4 = F(s + h*k3)
                s = s + h/6 * (k1 + 2*k2 + 2*k3 + k4)
        return np.sum(wt * val(*s, *at.T)**power)
    a, b = f
    def d1(F, i):
        e = [0, 0]; e[i] = a
        return (F(*e) - F(*[-x for x in e])) / (2 * a)
    def d2(F):
        return (F(a, b) - F(a, -b) - F(-a, b) + F(-a, -b)) / (4 * a * b)
    qA = lambda x, y: quantum(x, y, Aq[2])
    return [(d1(qA, 0), d1(classical, 0)), (d1(qA, 1), d1(classical, 1)), (d2(qA), d2(classical))]


def main():
    tot = 0
    for name, gen in (('qubit', lambda s: random_case(2, s)), ('qutrit', lambda s: random_case(3, s)),
                      ('Gibbs qutrit', lambda s: thermal_case(s))):
        for s in range(100, 104):
            q = data(*gen(s))
            if is_pd(cov(q)):
                tot += check(q)
    print('  exact identities checked:', tot)
    rho, A = thermal_case(101)
    q = data(rho, A)
    for lab, (x, y) in zip(('d<A3>/df1', 'd<A3>/df2', 'd2<A3>/df1df2'), kicked(q, rho, A)):
        print(f'  finite kicks  {lab:14s} quantum {x:+.5f}  classical {y:+.5f}')
        assert abs(x - y) < 2e-2 * (1 + abs(x))


if __name__ == '__main__':
    main()
