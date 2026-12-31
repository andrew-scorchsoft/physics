"""D360 cross-checks. Run with Python, NumPy, SymPy and SciPy.

Reuse the two tree implementations, but test their agreement away from the
forward locus as well. The first three tests are exact samples modulo 65521.
The final one is a numerical comparison using the original KK heat trace.
"""
from itertools import combinations
from random import Random

import numpy as np
from scipy.special import expn

import check_scalar as scalar
import check_tree as tree
import check_tree_forward as forward

MOD = tree.MOD


def soft_derivatives(p, endpoint, charges):
    """Differentiate E(endpoint + t*(p-endpoint), q) at t=0 with q fixed."""
    pl = endpoint[tree.L].sum(axis=1) % MOD
    dl = (p-endpoint)[tree.L].sum(axis=1) % MOD
    det = tree.pf(pl)
    assert det.all()
    inv = np.array([tree.inv(d) for d in det])
    dinv = -tree.dot(tree.six(pl), tree.six(dl))*inv % MOD * inv % MOD

    # Both X and [top] X q_j q_j are linear in the triplet momentum.
    x, y = [], []
    for momentum in (pl, dl):
        arms = [tree.one_arm(q, tree.star(momentum)) for q in charges]
        x.append([arm[0] for arm in arms])
        y.append([arm[1] for arm in arms])
    left, right = tree.left, tree.right
    f = [tree.dot(a[left], a[right]) for a in x[0]]
    df = [(tree.dot(a[left], b[right])+tree.dot(b[left], a[right])) % MOD
          for a, b in zip(*x)]
    g = inv[left]*inv[right] % MOD
    dg = (inv[left]*dinv[right]+dinv[left]*inv[right]) % MOD
    double = (dg*f[0] % MOD * f[1] + g*df[0] % MOD * f[1]
              + g*f[0] % MOD * df[1]).sum() % MOD

    def local(a, b):
        return tree.dot(a, b.sum(axis=1, keepdims=True)-b).sum(axis=1) % MOD

    single = (dinv*local(*y[0]) + inv*(local(y[1][0], y[0][1])
                                      + local(y[0][0], y[1][1]))).sum() % MOD
    return double, single


def check_soft_zeros():
    # Subtracting the endpoint enforces a zero automatically. A double zero
    # also needs the first derivative to vanish, which is a separate test.
    count = 0
    for seed in (5, 9, 13, 17, 22, 30, 34, 41):
        lam, p = tree.fixture(seed, 1)
        q, _ = tree.random_arms(lam, seed)
        for i in range(8):
            charges = [tree.shift(p, a, (i, (i+1) % 8))
                       for a in (q[:, :, :4], q[:, :, 4:8])]
            w = tree.endpoint(p, i, (i-1) % 8)
            assert len(set(w)) == 8
            x, y = soft_derivatives(p, p*w[:, None, None] % MOD, charges)
            assert x == y and x, (seed, i, x, y)
            count += 1
    print(count, 'scalar soft derivatives cancel, with both terms nonzero')


def scalar_tree(p):
    """Use SCALAR's labelled vertices with all 48 allowed triplets present."""
    old = scalar.gram, scalar.zero
    scalar.gram = [[int(tree.pf(a+b)) for a in p] for b in p]
    scalar.zero = 0
    scalar.dot.cache_clear()
    try:
        ends = [a for a in combinations(range(8), 3) if 0 < sum(i < 4 for i in a) < 3]
        assert len(ends) == 48 and all(scalar.pole(a) % MOD for a in ends)
        v = {a: scalar.end(a)*tree.inv(scalar.pole(a)) % MOD for a in ends}
        single = sum(v[a]*scalar.central(a) for a in ends)
        double = sum(v[a]*v[b]*scalar.central(a, b)
                     for a, b in combinations(ends, 2) if not set(a).intersection(b))
        return (scalar.central()+single+double) % MOD
    finally:
        scalar.gram, scalar.zero = old
        scalar.dot.cache_clear()


def check_nonforward():
    rng = Random(73)
    assignments = list(combinations(range(8), 4))
    eta = np.zeros((8, 2, 8), dtype=np.int64)
    for i in range(4):
        eta[i, 0, 2*i] = eta[i, 1, 2*i+1] = 1
    count = 0
    for seed in (5, 9, 13, 17):
        lam, p = tree.fixture(seed, 1)
        for top in [assignments[0], *rng.sample(assignments[1:], 5)]:
            order = list(top)+sorted(set(range(8))-set(top))
            q, jac = tree.remove_Q(lam[order] @ eta % MOD)
            value = tree.tree(p[order], [q, q])*jac**2 % MOD
            assert value == scalar_tree(p[order]), (seed, top)
            count += 1
    print(count, 'generic nonforward scalar components agree with the supertree')


def check_asymmetric_forward():
    # Replace the last two external spinor pairs by A and -A^(-T).
    # Their sum cancels the first two momenta for each value of r.
    count = 0
    for seed in (1, 9, 13, 17, 27):
        for r in (2, 3, 5, 11, 29, 47):
            lam, _ = tree.fixture(seed)
            a = np.array([[1, 1], [1, -r]], dtype=np.int64)
            b = -tree.inverse_det(a)[0].T % MOD
            lam[2:4, :2, 0] = a.T
            lam[2:4, 2:, 1] = b.T
            p = tree.wedges(lam)
            assert not (p.sum(axis=0) % MOD).any()
            s = tree.pf(p[:1]+p[1:4])
            assert len(set(s)) == 3
            assert np.count_nonzero(tree.pf(p[tree.L].sum(axis=1) % MOD)) == 40
            q = forward.state_trace(lam)
            double, single = tree.exchange(p, [q, q], forward=True)
            h, v = forward.quadratic_part(p)
            assert v and (double-single-h+8*v) % MOD == 0, (seed, r)
            count += 1
    print(count, 'forward traces with distinct s, t and u give E-H = -8V')


def check_heat():
    # Compare to check_lattice.py using a direct proper-time integral for
    # each original KK mode. expn(2,a*t)/t integrates exp(-a*u)/u^2 from t
    # to infinity, including a=0. Remove the zero-winding part only.
    targets = {0.8: 0.00012331959450962269, 1.3: 5.36084146623850921e-6}
    m, n = np.mgrid[-36:37, -20:21]
    x = np.arange(64)/64
    for y, v in ((0.8, 1.0), (1.3, 1.0), (0.8, 3.2), (1.3, 0.7)):
        t = v/300
        values = []
        for shear in x:
            mass2 = 4*np.pi**2*((m-shear*n)**2+(y*n)**2)/(v*y)
            values.append(expn(2, mass2*t).sum()/(16*np.pi**2*t)-v/(128*np.pi**3*t**2))
        coefficient = np.mean(np.cos(2*np.pi*x)*np.array(values)**2)
        assert abs(coefficient*v**2/targets[y]-1) < 1.e-9, (v, y, coefficient)
        print('Direct KK heat sum, area', v, 'y', y, 'charge one J_f^2', coefficient)


if __name__ == '__main__':
    check_soft_zeros()
    check_nonforward()
    check_asymmetric_forward()
    check_heat()
