"""D132 checks fixed in BENCHMARK.md. Run with OPENBLAS_NUM_THREADS=1."""
from math import cos, exp, log, pi, sin, sqrt

import mpmath as mp
import numpy as np
from scipy.integrate import quad


def calculate(order, lam, real=False):
    """order[i,j] is true iff i strictly precedes j. Field units rho = 1."""
    n = len(order)
    pred = order.sum(axis=0)
    s = pred.std() if n else 0
    w = np.maximum(1/(n+1), np.exp(-lam*pred/s)) if s else np.ones(n)
    link = (order & ~(order @ order)).astype(float)
    delta = (link-link.T)/(2*pi*sqrt(6))
    product = np.outer(w, w)
    skew = delta*product
    if real:
        left, values, _ = np.linalg.svd(skew)
        positive = ((left*values) @ left.T + 1j*skew)/2
    else:
        values, vectors = np.linalg.eigh(1j*skew)
        positive = (vectors*np.maximum(0, values)) @ vectors.conj().T
    return positive/product, delta, w


def finite():
    worst = np.zeros(4)
    for seed in (132, 88132):
        rng = np.random.default_rng(seed)
        # Finite de Sitter box conditional on N. Only the induced order is used.
        n = 96
        u = rng.uniform(1/27, 1, n)**(-1/3)
        x = rng.uniform(-.42, .42, (n, 3))
        order = u[:, None]-u > np.linalg.norm(x[:, None]-x, axis=2)
        assert (order @ order).any() and not ((order @ order) & ~order).any()
        for lam in (0., 1/12, 1/6, 1/3):
            worst = np.maximum(worst, check(order, lam, rng))
    # One high-count point above an antichain forces the floor to engage.
    star = np.zeros((324, 324), bool)
    star[:-1, -1] = True
    assert calculate(star, 1/3)[2][-1] == 1/325
    worst = np.maximum(worst, check(star, 1/3, rng))
    for n in (0, 1, 12):
        cov, _, weights = calculate(np.zeros((n, n), bool), 1/3)
        assert np.all(weights == 1) and not cov.any()
    print('Relative PSD, commutator, real SVD, relabelling errors')
    print(' '.join(f'{x:.3g}' for x in worst))
    assert max(worst) < 1e-9


def check(order, lam, rng):
    cov, d, _ = calculate(order, lam)
    other = calculate(order, lam, real=True)[0]
    perm = rng.permutation(len(d))
    ix = np.ix_(perm, perm)
    relabelled = calculate(order[ix], lam)[0]
    norm = np.linalg.norm
    assert norm(cov - cov.conj().T) <= 1e-9*norm(cov)
    return (max(0., -np.linalg.eigvalsh(cov)[0])/norm(cov),
            norm(cov-cov.T-1j*d)/norm(d), norm(other-cov)/norm(cov),
            norm(cov[ix]-relabelled)/norm(cov))


def exponent(T, b, lam):
    """Population deviation of v/c after dropping its constant term."""
    L = (1+b)*log(T)
    def point(y):
        z = exp(y-L)
        return -y+z*(3-z*(1.5-z/3))
    def average(f):
        return quad(lambda y: exp(-3*y)*(1+exp(y-L)*T**-99)**3*f(y),
                    0, L, epsabs=1e-14, epsrel=1e-13)[0]
    mass = average(lambda _: 1)
    mean = average(point)/mass
    return lam/sqrt(average(lambda y: (point(y)-mean)**2)/mass)


def ratio(T, b, p):
    """Logarithmic integration near u=0 and oscillatory panels above u=1."""
    def density(y):
        z = exp(y)/T
        return z**(2*p-1)*exp(2*p*z*(-3+z*(1.5-z/3)))
    lo = -b*log(T)
    tol = dict(epsabs=2e-12, epsrel=1e-11)
    mass = quad(density, lo, log(T), **tol)[0]
    def part(trig, weight):
        value = quad(lambda y: density(y)*trig(2*exp(y)), lo, 0, **tol)[0]
        left = 1
        while left < T:
            right = min(2*left, T)
            value += quad(lambda u: density(log(u))/u, left, right,
                          weight=weight, wvar=2, **tol)[0]
            left = right
        return value/mass
    return part(cos, 'cos')+1j*part(sin, 'sin')


def series(T, b, p):
    """Independent oscillatory integral by moments in z, at the same p."""
    with mp.workdps(45):
        p = mp.mpf(p)
        a, z, h = 2*p-1, mp.mpf(T)**(-1-b), 2j*T
        # I_j integrates z^(a+j-1) exp(h z) from the cutoff to one.
        moment = mp.gammainc(a, -h*z, -h)/(-h)**a
        top, bottom = mp.exp(h), mp.exp(h*z)
        c = [mp.mpf(1)]
        num, den = 0, 0
        for j in range(144):
            t = a+j
            den += c[j]*(-mp.expm1(t*mp.log(z))/t if t else -mp.log(z))
            num += c[j]*moment
            moment = (top-z**t*bottom-t*moment)/h
            # Coefficients of exp(-6pz + 3pz^2 - 2pz^3/3).
            c.append(p*(-6*c[j] + (6*c[j-1] if j else 0)
                        - (2*c[j-2] if j >= 2 else 0))/(j+1))
        return complex(num/den)


def times():
    worst = 0.
    print('b T |r| for lambda = 1/3, 1/6, 1/12')
    for b in (1, 2):
        for T in (100, 10000, 1000000):
            values = []
            for lam in (1/3, 1/6, 1/12):
                p = exponent(T, b, lam)
                r = ratio(T, b, p)
                worst = max(worst, abs(r-series(T, b, p)))
                values.append(abs(r))
            print(b, T, *(f'{v:.10g}' for v in values))
            if T == 1000000:
                assert values[0] < .01
                assert abs(values[1]-b/(1+b)) < .06
    print('Largest complex ratio difference', worst)
    assert worst < 1e-9


def signs():
    """Additional PAST check with G33's negative retarded half and k != 1."""
    u, weights = np.polynomial.legendre.leggauss(42)
    u = 1.7+1.4*u
    profile = np.sqrt(1.4*weights)/u  # u times the square root of dV_time
    worst = 0.
    for k in (.07, 1.7, 6.5):
        delta = np.outer(profile, profile)*np.sin(k*(u[:, None]-u))/k
        g = np.triu(delta, 1)
        columns = profile[:, None]*np.column_stack((np.cos(k*u), np.sin(k*u)))
        for b in (.12, 4., 48.):
            eye = np.eye(len(g))
            graph = np.vstack((eye, b*g.T))
            q = np.linalg.qr(graph)[0]
            compressed = q.T @ np.vstack((-1j*q[len(g):], 1j*q[:len(g)]))
            eigen, vectors = np.linalg.eigh(compressed)
            coord = graph.T @ q @ vectors
            via_graph = (coord*np.maximum(eigen, 0)) @ coord.conj().T/b
            m = columns.T @ np.linalg.solve(eye+b*b*g@g.T, columns)/k
            squeeze = sqrt(np.linalg.det(m))*np.linalg.inv(m)
            via_modes = columns @ squeeze @ columns.T/(2*k)+.5j*delta
            err = np.linalg.norm(via_modes-via_graph)/np.linalg.norm(via_graph)
            worst = max(worst, err)
    print('Signed PAST graph against two-column kernel', worst)
    assert worst < 1e-9


if __name__ == '__main__':
    finite()
    times()
    signs()
