"""Check the pair projection in JOINT.md in one dimension, mass one.

Compare continuum rapidity quadrature with periodic spatial momentum sums.
The rapidity measure's common factor 1/(4 pi) cancels on normalising.
"""
import numpy as np
from scipy.special import roots_legendre


def bump(x):
    return np.exp(-1/np.maximum(1e-100, 1-(x/.3)**2))


def pair(a, b):
    return bump(a-.4)*bump(b-1.2) + bump(a-1.2)*bump(b-.4)


def continuum(eta, order):
    # θ1 = Y+t, θ2 = Y-t. Band |t|<=1. P = 2 sinh(y).
    # dθ1 dθ2 = 2 dP dt / sqrt(P² + 4 cosh²(t)).
    x, w = roots_legendre(order)
    y = (eta + .8 + 1.5*x)[:, None]
    p = 2*np.sinh(y)
    t = x[None, :]
    energy = np.hypot(p, 2*np.cosh(t))
    rel = np.arcsinh(p/(2*np.cosh(t))) - eta
    phi = pair(rel+t, rel-t)
    inner = 2*w[None, :]/energy
    outer = 3*w*np.cosh(y[:, 0])
    num = outer @ ((inner*phi).sum(1)**2 / inner.sum(1))
    den = outer @ ((inner*phi**2).sum(1))
    return num/den


def box(eta, step):
    # Distinct calculation in ordinary momentum, retaining lattice fibres.
    lo = int(np.floor(2*np.sinh(eta+.1)/step))
    hi = int(np.ceil(2*np.sinh(eta+1.5)/step))
    num, den = 0., 0.
    for j in range(lo, hi+1):
        p = j*step
        radius = np.sinh(1)*np.hypot(1, p/(2*np.cosh(1)))
        k = step*np.arange(np.ceil(j/2-radius/step), np.floor(j/2+radius/step)+1)
        ell = p-k
        w = step**2/(np.hypot(1, k)*np.hypot(1, ell))
        phi = pair(np.arcsinh(k)-eta, np.arcsinh(ell)-eta)
        num += (w @ phi)**2 / w.sum()
        den += w @ phi**2
    return num/den


if __name__ == '__main__':
    print('rapidity, gamma, continuum (two orders), box (two spacings)')
    for eta in (-2, 0, 1, 2, 5, 10):
        a, b = [continuum(eta, n) for n in (384, 768)]
        assert abs(a-b) < 1e-5
        vals = []
        if abs(eta) <= 2:
            vals = [box(eta, h) for h in (.04, .01)]
            assert abs(vals[-1]-b) < .002
        print(eta, *(round(v, 7) for v in [np.cosh(eta), a, b] + vals))
