"""D360. Exact finite-field tests for TREE.md. Run with Python and NumPy.

Indices start at 0. State trace has eta order 5,7 (paper numbering) per R.
A non-zero test modulo p disproves a rational zero. A zero on finite samples
is a check only. All products are reduced to fit signed int64.
"""
from itertools import combinations
from random import Random
import numpy as np

MOD = 65521
legs = tuple(range(8))
L = np.array(list(combinations(legs, 3)))
rest = np.array([[i for i in legs if i not in l] for l in L])
left, right = np.array([(i, j) for i, j in combinations(range(56), 2)
                        if not set(L[i]) & set(L[j])]).T
assert len(left) == 280
ii, jj = np.triu_indices(4, 1)
dual_idx = [5, 4, 3, 2, 1, 0]
signs = np.array([1, -1, 1, 1, -1, 1])


def inv(n):
    return pow(int(n), -1, MOD)


def inverse_det(m):
    n = len(m)
    a = np.hstack((m % MOD, np.eye(n, dtype=np.int64)))
    det = 1
    for i in range(n):
        js = np.flatnonzero(a[i:, i])
        if not len(js):
            raise ZeroDivisionError('singular matrix')
        j = js[0]+i
        if i != j:
            a[[i, j]] = a[[j, i]]
            det = -det
        det = int(det*a[i, i] % MOD)
        a[i] = a[i] * inv(a[i, i]) % MOD
        col = a[:, i].copy()
        col[i] = 0
        a = (a - col[:, None] * a[i]) % MOD
    return a[:, n:], det


def tr(a):
    return a.swapaxes(-1, -2)


def wedges(lam):
    a = lam[:, :, :1] * tr(lam[:, :, 1:])
    return (a - tr(a)) % MOD


def six(m):
    return m[..., ii, jj]


def dual(a):
    return a[..., dual_idx]*signs % MOD


def star(m):
    a = np.zeros_like(m)
    a[..., ii, jj] = dual(six(m))
    return (a - tr(a)) % MOD


def dot(a, b):
    return (a*dual(b)).sum(axis=-1) % MOD


def pf(m):
    a = six(m)
    return (a[..., :3]*dual(a)[..., :3]).sum(axis=-1) % MOD


def endpoint(p, soft=0, ref=7):
    free = [i for i in legs if i not in (soft, ref)]
    w = np.zeros(8, dtype=np.int64)
    w[ref] = 1
    w[free] = -inverse_det(six(p[free]).T)[0] @ six(p[ref]) % MOD
    assert not (w @ six(p) % MOD).any()
    return w


def remove_Q(q):
    """Restrict a 4x8 array of odd directions to Q=0, with delta Jacobian."""
    iq, jac = inverse_det(q.sum(axis=0)[:, :4])
    change = np.vstack((-iq @ q.sum(axis=0)[:, 4:] % MOD, np.eye(4, dtype=np.int64)))
    return q @ change % MOD, jac


def shift(p, q, piv):
    i, j = piv
    d = -inverse_det(p[i] + p[j])[0] @ (q[i] + q[j]) % MOD
    out = (q + p @ d) % MOD
    assert not out[list(piv)].any() and not (out.sum(axis=0) % MOD).any()
    return out


def one_arm(q, dp):
    """Two-form X, and Y_lj^{AB} = [top] X_l q_j^A q_j^B."""
    ql = q[L].sum(axis=1) % MOD
    x = (tr(ql) @ dp % MOD) @ ql % MOD
    qr = np.concatenate((q[rest], ql[:, None]), axis=1)
    y = (qr @ star(x)[:, None] % MOD) @ tr(qr) % MOD
    return six(x), six(y)


def exchange(p, q, forward=False, residue=None):
    pl = p[L].sum(axis=1) % MOD
    d = pf(pl)
    if residue is not None:
        assert not d[residue] and np.count_nonzero(d) == 55
        d[residue] = 1
    elif forward:
        # Only used for direct evaluation of the already regulated limits.
        assert np.count_nonzero(d) in (16, 40)
    else:
        assert d.all()
    den = np.array([inv(x) if x else 0 for x in d])
    (a, y), (b, z) = [one_arm(r, star(pl)) for r in q]
    pair = dot(a[left], a[right]) * dot(b[left], b[right]) % MOD
    pair = pair * den[left] % MOD * den[right] % MOD
    c = dot(y, z.sum(axis=1, keepdims=True) - z).sum(axis=1) % MOD
    if residue is not None:
        pair = pair[(left == residue) | (right == residue)]
        c = c[residue:residue+1]
        den = den[residue:residue+1]
    return int(pair.sum() % MOD), int((c*den).sum() % MOD)


def tree(p, q, piv=(0, 1), ref=7, pieces=False):
    q = [shift(p, arm, piv) for arm in q]
    b = endpoint(p, piv[0], ref)
    h, c = exchange(p, q)
    hs, cs = exchange(p*b[:, None, None] % MOD, q)
    if pieces:
        return h, c, hs, cs
    return (h - c - hs + cs) % MOD


def fixture(seed, t=0):
    """Exact symplectic shears from a 4D massless seed and two forward pairs."""
    rng = Random(seed)
    e = np.eye(4, dtype=np.int64)
    a = np.array([[1, 1, 0, 0], [1, -1, 0, 0],
                  [0, 0, -inv(2), -inv(2)], [0, 0, -inv(2), inv(2)]])
    lam = np.zeros((8, 4, 2), dtype=np.int64)
    lam[0], lam[1] = e[:, [0, 2]], e[:, [1, 3]]
    lam[2], lam[3] = a[:, [0, 2]], a[:, [1, 3]]
    for i in (4, 6):
        lam[i] = np.array([rng.randrange(-8, 9) for _ in range(8)]).reshape(4, 2)
        lam[i+1] = lam[i]*[-1, 1]
    for i in legs:
        j = (i+3) % 8
        r = t*rng.randrange(1, 10) % MOD
        lam[i, :, 0] = (lam[i, :, 0] + r*lam[j, :, 0]) % MOD
        lam[j, :, 1] = (lam[j, :, 1] - r*lam[i, :, 1]) % MOD
    p = wedges(lam)
    assert not (p.sum(axis=0) % MOD).any()
    return lam % MOD, p


def det4(a, b, c, d):
    return int(dot(six(np.outer(a, b) - np.outer(b, a)),
                   six(np.outer(c, d) - np.outer(d, c))))


def test_hsw(lam, p, last):
    """Compute HSW (143)-(144) independently using bracket contractions."""
    pol = lam[legs, :, [0]*7+[last]]
    q = pol[:, :, None] * np.eye(8, dtype=np.int64)[:, None, :]
    r, jac = remove_Q(q)
    actual = tree(p, [r, r])*jac**2 % MOD
    den = pf(p[L].sum(axis=1) % MOD)
    cur = []
    for l in L:
        c = np.zeros(4, dtype=np.int64)
        for i in l:
            a, b = lam[i].T
            c += det4(*pol[l], a)*b - det4(*pol[l], b)*a
        cur.append(c % MOD)
    fact = 0
    for i, j in zip(left, right):
        mid = sorted(set(legs) - set(L[i]) - set(L[j]))
        num = det4(cur[i], *pol[mid], cur[j])
        fact += num**2 * inv(den[i]) * inv(den[j])
    contact = 0
    for k in combinations(legs[1:], 3):
        g = [0, *k]
        other = sorted(set(legs)-set(g))
        contact += (det4(*pol[g])*det4(*pol[other]))**2
    assert contact % MOD and actual == (fact - 2*contact) % MOD, (
        last, actual, fact % MOD, contact % MOD, (actual-fact)*inv(contact) % MOD)
    return actual


def random_arms(lam, seed):
    rng = np.random.default_rng(seed)
    eta = rng.integers(0, MOD, size=(8, 2, 16), dtype=np.int64)
    eta[:, :, 4:] -= eta[:, :, :4] @ (
        inverse_det((lam @ eta[:, :, :4]).sum(axis=0))[0] @
        (lam @ eta[:, :, 4:]).sum(axis=0) % MOD)
    eta = eta[:, :, 4:] % MOD
    q = lam @ eta % MOD
    assert not (q.sum(axis=0) % MOD).any()
    return q, eta


def test_ward(lam, p, seed):
    q, eta = random_arms(lam, seed)
    pair = [q[:, :, :4], q[:, :, 4:8]]
    vals = [tree(p, pair, piv) for piv in ((0, 1), (1, 0), (2, 3), (4, 7), (6, 2))]
    assert vals[0] and len(set(vals)) == 1
    assert tree(p, pair, ref=6) == vals[0]
    # A change of the original data along a bar Q orbit.
    d = np.arange(16, dtype=np.int64).reshape(4, 4)
    assert vals[0] == tree(p, [(pair[0]+p @ d) % MOD, pair[1]])
    # Negative control: the sum of exchanges in the pivot gauge is not enough.
    h, c, hs, cs = tree(p, pair, pieces=True)
    assert (hs - cs) % MOD and (h-c) % MOD != vals[0]
    # SU(2) mixing: take the (5,3) coefficient after eta2 -> eta1.
    mixing = 0
    for i in range(5):
        cols = [j for j in range(5) if i != j]
        mixing += (-1)**i*tree(p, [q[:, :, cols], q[:, :, [i, 5, 6, 7]]])
    assert mixing % MOD == 0
    # R pair creation: top (6,4) coefficient of sum eta_i0 eta_i1 times A.
    total = 0
    for i, j in combinations(range(6), 2):
        cols = [k for k in range(6) if k not in (i, j)]
        omega = (eta[:, 0, i] @ eta[:, 1, j] - eta[:, 0, j] @ eta[:, 1, i]) % MOD
        total += (-1)**(i+j-1)*int(omega)*tree(p, [q[:, :, cols], q[:, :, 6:10]])
    assert total % MOD == 0
    return vals[0]


def test_residue(lam, seed):
    """Reach a simple 012 pole. Reduce its internal state sum to an on-shell six-tree."""
    def shear(t):
        out = lam.copy()
        out[0, :, 0] = (lam[0, :, 0]+t*lam[3, :, 0]) % MOD
        out[3, :, 1] = (lam[3, :, 1]-t*lam[0, :, 1]) % MOD
        return out

    d0, d1 = [int(pf(wedges(shear(t))[:3].sum(axis=0))) for t in (0, 1)]
    lp = shear(-d0*inv(d1-d0) % MOD)
    p = wedges(lp)
    pl = p[:3].sum(axis=0) % MOD
    assert not pf(pl) and not (p.sum(axis=0) % MOD).any()
    q, _ = random_arms(lp, seed)
    arms = [q[:, :, :4], q[:, :, 4:8]]
    h, c = exchange(p, [shift(p, r, (0, 1)) for r in arms], residue=0)
    # No second term in (2) has a pole on this fixture.
    assert pf((p*endpoint(p)[:, None, None] % MOD)[L].sum(axis=1)).all()
    # Evaluate (4 x 6) sew with the unshifted charges. X is decomposable
    # on this pole, so its two linear constraints can be eliminated directly.
    local, factors = [], []
    jac = 1
    for r in arms:
        ql = r[:3].sum(axis=0) % MOD
        x = (ql.T @ star(pl) % MOD) @ ql % MOD
        t = np.vstack((-inverse_det(x[:2, :2])[0] @ x[:2, 2:] % MOD,
                       np.eye(2, dtype=np.int64)))
        assert not (x @ t % MOD).any()
        jac = jac*int(x[0, 1]) % MOD
        lower = np.concatenate((r[3:], ql[None])) @ t % MOD
        local.append(six(wedges(lower)))
        triples = np.array(list(combinations(range(5), 3)))
        pk = p[3:][triples].sum(axis=1) % MOD
        qk = lower[triples].sum(axis=1) % MOD
        factors.append(dot(six(pk), six(wedges(qk))))
    # The diagonal six-point epsilon contractions vanish on shell.
    assert not dot(*local).any()
    six_c = int(dot(local[0].sum(axis=0), local[1].sum(axis=0)))
    six_p = sum(int(x)*int(y)*inv(d) for x, y, d in zip(*factors, pf(pk)))
    assert (h-c) % MOD == jac*(six_p-six_c) % MOD and h and c
    return (h-c) % MOD


if __name__ == '__main__':
    for seed in (5, 9, 13):
        lam, p = fixture(seed, 1)
        print('generic fixture', seed, 'HSW B8 and B7 B--',
              test_hsw(lam, p, 0), test_hsw(lam, p, 1),
              'pivot, bar Q and R sample', test_ward(lam, p, seed),
              '4 x 6 residue', test_residue(lam, seed))
