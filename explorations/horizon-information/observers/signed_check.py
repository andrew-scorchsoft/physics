"""D98. Unit spacings and collars, radii (rho,1,rho). Run with Python 3."""
import numpy as np
from scipy.optimize import brentq, minimize


def scalar(rho):
    # Tangency at x = sqrt(2) exp(s). A(s) = p (s + c) at equality.
    c = np.log(np.sqrt(2) * rho)

    def gap(s):
        a = np.arccosh(np.sqrt(2) * np.cosh(s))
        slope = np.sqrt(2) * np.sinh(s) / np.sqrt(np.cosh(2*s))
        return (s + c) * slope - a

    s = brentq(gap, 0, 20)
    p = np.arccosh(np.sqrt(2) * np.cosh(s)) / (s + c)
    return 2 * (p**-2 - 1)


def simplex(rho, Q):
    # Direct B_p and gradient. Take all weights free, start off symmetry.
    p = (1 + Q/2)**-0.5
    a, b = (1+p)/2, (1-p)/2
    coeff = np.exp(p * np.diff(np.log([rho, 1., rho])))

    def loss(w):
        u, v = w[:-1], w[1:]
        left = coeff * u**a * v**b
        right = u**b * v**a / coeff
        grad = np.full(3, 2.)
        grad[:-1] -= (a*left + b*right) / u
        grad[1:] -= (b*left + a*right) / v
        return 2*w.sum() - (left + right).sum(), grad

    fit = minimize(loss, [.12, .6, .28], method='SLSQP', jac=True,
                   bounds=[(1e-12, 1)]*3, options={'ftol': 1e-14},
                   constraints={'type': 'eq', 'fun': lambda w: w.sum()-1})
    assert fit.success, fit.message
    value, grad = loss(fit.x/fit.x.sum())
    # By concavity and homogeneity, max B <= max_i partial_i B.
    return -value, -grad.min()


def linear_test(rho, n):
    # Maximise a lower bound from the original form over linear splines.
    def loss(v):
        f = np.r_[1., v]
        d = np.log(rho * f[-1])
        energy = 1 + n * np.diff(f) @ np.diff(f)
        cells = 1 / (n * f[:-1] * f[1:])
        integral = cells.sum()
        grad = 2*n * np.diff(f)
        grad[:-1] -= 2*n * np.diff(f)[1:]
        grad /= energy
        grad -= (cells + np.r_[cells[1:], 0]) / (v * integral)
        grad[-1] -= 2 / (d * v[-1])
        return np.log(energy * integral / d**2), grad

    fit = minimize(loss, np.linspace(1., 3., n+1)[1:], jac=True, method='BFGS',
                   options={'gtol': 1e-8})
    assert fit.x.min() > 0 and np.linalg.norm(fit.jac, np.inf) < 1e-6
    return 2 * np.expm1(-fit.fun)


if __name__ == '__main__':
    print(' rho       Q scalar       Q simplex       test n=8      test n=32      test n=128')
    for rho in [1.1, 1.5, 2., 3., 10.]:
        Q = scalar(rho)
        full = brentq(lambda Q: simplex(rho, Q)[0], .001, 100.)
        assert abs(Q - full) < 1e-9
        assert simplex(rho, Q * (1-1e-5))[0] > 0
        assert simplex(rho, Q * (1+1e-5))[1] < 0
        lower = [linear_test(rho, n) for n in [8, 32, 128]]
        assert lower[0] < lower[1] < lower[2] < Q
        print(f'{rho:4.1f}', *(f'{x:14.10f}' for x in [Q, full, *lower]))
