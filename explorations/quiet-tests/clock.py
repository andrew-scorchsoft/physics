"""Finite algebra of CLOCK.md, not a simulation of its infinite patch."""
import numpy as np
from scipy.linalg import solve_triangular


def covariance(order, rho, b, period, origin=0):
    """order[i,j] means i precedes j. Return the point kernel and commutator."""
    link = (order & ~(order @ order)).astype(float)
    g = -link.T / (2*np.pi*np.sqrt(6*rho))
    height = order.sum(axis=0) - origin
    eye = np.eye(len(g))
    answer = np.zeros_like(g, dtype=complex)
    for phase in range(period):
        slab = (height + phase)//period
        inside = g * (slab[:, None] == slab)
        # Normalise the skew matrix in the metric H, here via Cholesky.
        lower = np.linalg.cholesky(eye + b*b*inside @ inside.T)
        a = solve_triangular(lower, inside - inside.T, lower=True)
        a = solve_triangular(lower, a.T, lower=True).T
        val, vec = np.linalg.eigh(1j*a)
        v = lower @ vec
        answer += (v*np.maximum(val, 0)) @ v.conj().T
        c = 1/b
        correction = np.sqrt(c)*eye + .5j*(g-inside)/np.sqrt(c)
        answer += correction @ correction.conj().T
    return rho*answer/period, rho*(g-g.T)


def main():
    rng = np.random.default_rng(132)
    u = np.exp(rng.uniform(-1, 1, 74))
    x = rng.uniform(-.65, .65, (len(u), 3))
    order = u[:, None]-u > np.linalg.norm(x[:, None]-x, axis=2)
    assert (order & ~(order @ order)).sum() == 452
    for rho, b, period in ((.02, 1, 1), (.05, 2, 4), (21, 1.25, 8), (130, 14, 12)):
        w, d = covariance(order, rho, b, period)
        perm = rng.permutation(len(x))
        ix = np.ix_(perm, perm)
        wp, _ = covariance(order[ix], rho, b, period, order.sum(axis=0)[-1]+3)
        h = 2.4
        wh, _ = covariance(order, h**4*rho, h*h*b, period)
        errors = np.array([np.linalg.norm(w-w.T-1j*d), np.linalg.norm(wp-w[ix]),
                           np.linalg.norm(wh/(h*h)-w),
                           max(0., -np.linalg.eigvalsh(w)[0])])/np.linalg.norm(w)
        print('rho, b, period, worst discrepancy', rho, b, period, max(errors))
        assert max(errors) < 1e-10


if __name__ == '__main__':
    main()
