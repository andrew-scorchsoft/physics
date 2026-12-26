"""Mixed response of a noncommuting two-spin Gibbs state.

Run python cubic.py to regenerate cubic.csv. The two records are first
moments of one odd observable at two times. The extra constraint is either
energy H or an even observable Q that does not commute with H. The model
is an independent finite system, with no gravitational input.
"""
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm
from scipy.optimize import root


BETA = .8
TIME = 1.2
AMPLITUDES = (.08, .04, .02, .01, .005, .0025)
I = np.eye(2)
X = np.fliplr(I)
Z = np.diag([1., -1.])
Y = -1j*Z@X
pair = np.kron
H = (.9*pair(Z, I)-.45*pair(I, Z)+.37*pair(X, X)
     +.23*pair(Y, Y)+.19*pair(Z, Z))
Q = pair(X, X)-.4*pair(Z, I)+.2*pair(I, Z)+.15*pair(Y, Y)
O = pair(X, I)+.45*pair(Z, X)
U = expm(1j*TIME*H)
ODD = np.array([O, U@O@U.conj().T])
BASE = expm(-BETA*H)
BASE /= np.trace(BASE)


def mean(state, tests):
    return np.einsum('ij,...ji->...', state, tests).real


def bkm(beta, tests):
    """Exact logarithmic-mean covariance in the energy eigenbasis."""
    energy, basis = np.linalg.eigh(H)
    p = np.exp(-beta*energy)
    p /= p.sum()
    L = np.diag(p)
    i, j = np.where(~np.eye(len(p), dtype=bool))
    L[i, j] = (p[i]-p[j])/(beta*(energy[j]-energy[i]))
    ops = basis.conj().T@tests@basis
    ops -= mean(np.diag(p), ops)[:, None, None]*np.eye(4)
    return np.einsum('ij,aij,bji->ab', L, ops, ops).real


def third(even, a, b, order=14):
    """Duhamel integral for the third derivative of the log partition function.

    All three operators are centred in BASE. Cyclicity of trace leaves two
    orderings on the simplex, with no further factorial.
    """
    p, basis = np.linalg.eigh(BASE)
    c, a, b = [basis.conj().T@v@basis for v in (even, a, b)]
    products = (np.einsum('ij,jk,ki->ijk', c, a, b)
                +np.einsum('ij,jk,ki->ijk', c, b, a))
    x, w = leggauss(order)
    s, t = np.meshgrid((x+1)/2, (x+1)/2)
    weight = (1-s)*np.outer(w, w)/4
    t *= 1-s
    return np.einsum('ijk,xyi,xyj,xyk,xy->', products, p**s[..., None],
                     p**t[..., None], p**(1-s-t)[..., None], weight).real


def state(tests, target):
    """Solve the exact exponential-family constraints, without the expansion."""
    def trial(theta):
        mat = expm(-BETA*H+np.einsum('a,aij->ij', theta, tests))
        return mat/np.trace(mat)

    def residual(theta):
        return mean(trial(theta), tests)-target

    fit = root(residual, np.zeros(len(tests)), tol=1.e-11)
    assert np.max(abs(residual(fit.x))) < 2.e-13
    result = trial(fit.x)
    assert np.linalg.eigvalsh(result)[0] > 0
    return result


def entropy(rho, sigma):
    """Spectral D(rho || sigma), with linear terms cancelled before summing."""
    p, u = np.linalg.eigh(rho)
    q, v = np.linalg.eigh(sigma)
    x = (p[:, None]-q)/q
    return np.sum(abs(u.conj().T@v)**2*q*((1+x)*np.log1p(x)-x))


def predictions(even):
    K = bkm(BETA, np.array([*ODD, even]))
    assert np.max(abs(K[2, :2])) < 1.e-14
    inv = np.linalg.inv(K[:2, :2])
    dual = np.einsum('ab,bij->aij', inv, ODD)
    T = np.array([[third(even, a, b) for b in dual] for a in dual])
    # Energy insertion independently predicted by differentiating K^{-1}.
    if np.allclose(even, H-mean(BASE, H)*np.eye(4)):
        def inverse(x):
            return np.linalg.inv(bkm(BETA+x, ODD))
        h = .001
        deriv = (inverse(-2*h)-8*inverse(-h)+8*inverse(h)-inverse(2*h))/(12*h)
        np.testing.assert_allclose(T, deriv, rtol=2.e-10, atol=1.e-12)
    induced = T.sum()/2  # unit target (1,1)
    mixed = -T[0, 1]/K[2, 2]  # coefficient of e y_1 y_2
    penalty = induced**2/(2*K[2, 2])  # fixed extra mean, y=(a,a)
    return induced, mixed, penalty


def check(name, observable):
    even = observable-mean(BASE, observable)*np.eye(4)
    tests = np.array([*ODD, even])
    induced, mixed, penalty = predictions(even)
    rows = []
    for a in AMPLITUDES:
        free = state(ODD, np.array([a, a]))
        fixed = state(tests, np.array([a, a, 0.]))
        response = mean(free, even)/a**2
        # The two ways of computing the conditional penalty must agree.
        gap = entropy(fixed, free)
        np.testing.assert_allclose(gap, entropy(fixed, BASE)-entropy(free, BASE),
                                   atol=2.e-14, rtol=0.)
        # Parity allows y1=a throughout the centred mixed difference.
        cubic = sum(sign*side*entropy(state(tests, a*np.array([1., sign, side])), BASE)
                    for sign in (-1., 1.) for side in (-1., 1.))/(4*a**3)
        rows.append(dict(extra=name, amplitude=a, induced_prediction=induced,
                         induced_measured=response, induced_error=abs(response-induced),
                         cubic_prediction=mixed, cubic_measured=cubic,
                         cubic_error=abs(cubic-mixed), quartic_prediction=penalty,
                         quartic_measured=gap/a**4, quartic_error=abs(gap/a**4-penalty)))
    return rows


def main():
    parity = pair(Z, Z)
    for even in (H, Q):
        np.testing.assert_allclose(parity@even@parity, even)
    np.testing.assert_allclose(parity@ODD@parity, -ODD, atol=1.e-14)
    assert np.linalg.norm(H@Q-Q@H) > .1
    assert np.linalg.norm(ODD[0]@ODD[1]-ODD[1]@ODD[0]) > .1
    rows = []
    for name, observable in [('H', H), ('Q', Q)]:
        data = check(name, observable)
        print(name, data[-1])
        for key in ('induced_error', 'cubic_error', 'quartic_error'):
            err = np.array([row[key] for row in data])
            assert np.all((err[:-1]/err[1:] > 3.5) & (err[:-1]/err[1:] < 4.5))
        rows.extend(data)
    with Path(__file__).with_suffix('.csv').open('w', newline='', encoding='utf-8') as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key:val if key == 'extra' else f'{val:.15g}'
                             for key, val in row.items()})


if __name__ == '__main__':
    main()
