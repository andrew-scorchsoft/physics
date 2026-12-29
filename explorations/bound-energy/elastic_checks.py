"""D249 analytic controls. No held-out cases, no astrophysical inference.

The material test differentiates the full trace integral in material labels
rather than differentiating the indicator of a moving ball. The dynamical
test diagonalises a bare stiffness matrix rather than evolving dressed
coordinates. The few field oscillators check algebra, not halo dynamics.
"""
from math import pi, sqrt

import numpy as np
from numpy.linalg import eigh, eigvalsh, norm
from scipy.special import roots_legendre, spherical_jn


def sphere():
    # Units R = rho = c = 1. dV/(4 pi) = a^2 da in reference labels.
    x, weight = roots_legendre(128)
    a = (x+1)/2
    weight = weight*a**2/2
    s = .037
    err = 0.
    for n in (1, 2, 5):
        k = n*pi
        u = spherical_jn(1, k*a)/spherical_jn(1, k)
        up = k*spherical_jn(1, k*a, derivative=True)/spherical_jn(1, k)
        assert abs(weight @ (u*u) - .5) < 2e-13

        def integrated(q, p):
            r = a+q*u
            jac = (r/a)**2*(1+q*up)
            density = 1/jac
            energy = density+.5*s*s*(density-1)**2
            pressure = .5*s*s*(density**2-1)
            return weight @ (jac*(energy-3*pressure)*spherical_jn(0, p*r))

        h = .0001/k**2
        for p in (0., .4, s*k, k, 2.3*k):
            d = lambda step: (integrated(step, p)-integrated(-step, p))/(2*step)
            measured = (4*d(h/2)-d(h))/3
            if p == k:
                exact = (3*s*s-1)*(-1)**(n+1)/2
            else:
                exact = spherical_jn(0, p)*(3*s*s*k*k-p*p)/(k*k-p*p)
            err = max(err, abs(exact-measured))
    assert err < 2e-9, err
    print('Moving volume, max absolute derivative error in units of 3M/R', err)


def evolve(om, w, f, v, times):
    # Unit inertias, acoustic frequencies om, field frequencies w, stiffness f.
    times = np.asarray(times)
    K = f/w[:, None]
    stiffness = np.block([[np.diag(om**2), f.T], [f, np.diag(w**2)]])
    lam, vec = eigh(stiffness)
    assert min(lam) > 0
    freq = np.sqrt(lam)
    modes = vec[:len(v)].T @ v
    angle = np.outer(freq, times)
    y = vec @ ((modes/freq)[:, None]*np.sin(angle))
    dy = vec @ (modes[:, None]*np.cos(angle))
    x, phi = y[:len(v)], y[len(v):]
    vx, pi_field = dy[:len(v)], dy[len(v):]
    D2 = np.diag(om**2)-K.T @ K
    field = ((w[:, None]*phi+K @ x)**2+pi_field**2)/(v @ v)
    ac = np.sum(vx*vx+x*(D2 @ x), axis=0)/(v @ v)
    assert np.max(abs(ac+field.sum(axis=0)-1)) < 1e-12
    for i in range(len(w)):
        W = w[i]
        kap = norm(K[i:], 2)
        target = np.sqrt(field[i:].sum(axis=0))
        limit = np.sin(np.minimum(pi/2, kap*times))
        assert np.all(target <= limit+1e-12)
        assert target.max() <= (norm(om*v)/norm(v)+kap)/W+1e-12
        d = sqrt(eigvalsh(D2)[-1])
        if W > d:
            assert target.max() <= (norm(K, 2)+kap)/(W-d)+1e-12
    return field


def controls():
    one = np.ones(1)
    n = 19
    b = ((n+1)**2-n**2)/((n+1)**2+n**2)
    field = evolve(one, one, np.array([[b]]), one, [n*pi/sqrt(1-b)])
    assert abs(field.item()-1) < 1e-12
    print('Commensurate resonant pair, transferred fraction', field.item())
    grid = np.r_[0., np.geomspace(1e-7, 1e3, 256)]
    f = np.array([[.025, .03], [.03, -.04], [.17, .19]])
    for coupling in (0., 1.):
        field = evolve(np.array([1., 2.]), np.array([.8, 1.005, 11.]),
                       coupling*f, np.array([1., -.3]), grid)
        if coupling == 0:
            assert field.max() < 1e-25
    print('Two acoustic modes and three field modes, ledger and inequalities passed')


if __name__ == '__main__':
    sphere()
    controls()
