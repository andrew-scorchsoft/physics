"""Verify the generic regulator orders, then project (1) directly and at (2)'s endpoint."""
import numpy as np
from check_tree import (MOD, L, inv, inverse_det, fixture, dot, six, pf,
                        exchange, tree, remove_Q, endpoint)


def jet(seed):
    # Eight shears give degree <=8 in each spinor and <=16 in each wedge.
    # Interpolate just the first two coefficients, with no numerical limit.
    u = np.arange(17, dtype=np.int64)
    v = np.ones((17, 17), dtype=np.int64)
    for j in range(1, 17):
        v[:, j] = v[:, j-1]*u % MOD
    weights = inverse_det(v)[0][1]
    ps = np.array([fixture(seed, int(t))[1] for t in u])
    p, dp = ps[0], (weights @ ps.reshape(17, -1)).reshape(8, 4, 4) % MOD
    # a=(b2/t,b3/t,b4/t,(b5-b6)/t,(b7-b8)/t,b6) in 1-based notation.
    matrix = np.vstack((six(p[[1, 2, 3, 4, 6]]), six(dp[4]+dp[5])))
    a = -inverse_det(matrix.T)[0] @ six(dp[6]+dp[7]) % MOD
    assert a.all() and a[-1] != 1 and len(set(a[:3])) == 3
    b = np.array([0, 0, 0, 0, a[5], a[5], 1, 1])
    # Omit b6' times p5,p6. It drops out of the first Pfaffian variation
    # in a null channel or the leading coefficient of a zero-momentum channel.
    db = np.array([0, *a[:3], a[3], 0, a[4], 0])
    pe = p*b[:, None, None] % MOD
    de = (dp*b[:, None, None]+p*db[:, None, None]) % MOD
    assert not (de.sum(axis=0) % MOD).any()
    return (p, dp), (pe, de)


def orders(p, dp, soft, seed):
    r, dr = (x[L].sum(axis=1) % MOD for x in (p, dp))
    degree = np.where(pf(r), 0, np.where(dot(six(r), six(dr)), 1,
                      np.where((r == 0).all(axis=(1, 2)) & (pf(dr) != 0), 2, 3)))
    expected = []
    for l in L:
        na, nb = np.count_nonzero(l//2 == 2), np.count_nonzero(l//2 == 3)
        key = tuple(sorted((na, nb)))
        expected.append({(0, 0): (1, 2), (0, 2): (1, 2), (1, 2): (1, 1),
                         (0, 1): (0, 1), (1, 1): (0, 0)}[key][soft])
    assert np.array_equal(degree, expected), (seed, soft, L[degree != expected])


def state_trace(lam):
    eta = np.zeros((8, 2, 8), dtype=np.int64)
    for i, j in [(2, 0), (3, 2), (4, 4), (5, 4), (6, 6), (7, 6)]:
        eta[i, 0, j], eta[i, 1, j+1] = 1, -1 if i in (5, 7) else 1
    return remove_Q(lam @ eta % MOD)[0]


def quadratic_part(p):
    """H from TRACE.md. E is obtained independently by exterior determinants."""
    x = [int(value) for value in pf(p[4]+p[:4])]
    y = [int(value) for value in pf(p[6]+p[:4])]
    z = int(pf(p[4]+p[6]))
    answer = 0
    v = sum(int(s)**2 for s in pf(p[0]+p[1:4]))
    for a in (-1, 1):
        for b in (-1, 1):
            for i in range(4):
                c = a*b*z+a*x[i]+b*y[i]
                for j in range(4):
                    if j == i:
                        continue
                    s = int(pf(p[i]+p[j]))
                    d = a*b*z-a*x[j]-b*y[j]
                    u, w = s+a*(x[i]+x[j]), s+b*(y[i]+y[j])
                    if i == 0:
                        answer += 2*s**4*inv(u*w)
                    answer += s*s*(x[i]**2*inv(c*u)+y[i]**2*inv(c*w)+z*z*inv(2*c*d))
    return answer % MOD, v % MOD


def check(seed):
    (p, dp), (pe, de) = jet(seed)
    orders(p, dp, 0, seed)
    orders(pe, de, 1, seed)
    # Check the non-degenerate tree before passing to the proven limit.
    lt, pt = fixture(seed, 1)
    qt = state_trace(lt)
    w = endpoint(pt)
    assert len(set(w)) == 8
    assert tree(pt, [qt, qt]) == tree(pt, [qt, qt], (3, 4))
    q = state_trace(fixture(seed)[0])
    v = int(pf(p[4]+p[6]))
    assert v
    he, ce = exchange(pe, [q, q], True)
    assert he == ce == 96*v*v % MOD
    h, c = exchange(p, [q, q], True)
    aux, external = quadratic_part(p)
    assert external and (h-c-aux+8*external) % MOD == 0
    print('forward seed', seed, 'both endpoint terms', he, 'ordinary H,C', h, c,
          'trace, H, E-H', (h-c) % MOD, aux, (h-c-aux) % MOD)


if __name__ == '__main__':
    for seed in (1, 9, 13):
        check(seed)
