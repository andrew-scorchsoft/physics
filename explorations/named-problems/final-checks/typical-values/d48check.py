"""Independent floating-point check of the D48 shell integrals. Python 3, NumPy, SciPy.

Uses rapidity itself and Gaussian quadrature. F is the real Laplace transform
at zero spatial frequency, evaluated using K1. The displayed sum uses F rather
than a supremum bound, so this script is only a check of the quadratures.
All integrals and the series are truncated. No certified inequalities here.

In null coordinates the equal-radius endpoints after rescaling are
(1,1) and (1/q,q), q=exp(-theta). On 0<a<1, 0<b<qa, the first endpoint
is tighter, leaving a transverse disc of squared radius
ab - max(0,a+b-1). The other half of the intersection has equal volume
under (a,b) -> (b/q,qa). Including the Jacobian 1/2 gives volume
pi * integral_0^1 [a^3 q^2/2 - max(0,(1+q)a-1)^2/2] da = pi*h/24.
With z=exp(-theta/2), sinh(theta/2)^2 dtheta = -(1-z^2)^2 dz/(2z^3).
"""
from math import comb, factorial, pi
import numpy as np
from scipy.special import k1, roots_legendre

rules = [
    ('K5', [1, -11.162625, 34.121125, -54.2645, 47.01, -16.704], (1.38, 1.39)),
    ('K7', [1, -9.4855703125, 23.463140625, -27.0155703125,
            13.553, -7.028, 15.844, -10.331], (1.28, 1.29))
]


def gauss(length, pieces, order):
    nodes, weights = roots_legendre(order)
    h = length / pieces
    x = np.arange(pieces)[:, None]*h + (1+nodes)*h/2
    return x.ravel(), np.tile(weights*h/2, pieces)


def check(a, s, refinement):
    denom = 3*sum(x/j for i, x in enumerate(a) for j in range(1, i+1))
    x, dx = gauss(5, 64*refinement, 12)
    theta, dt = gauss(32, 32*refinement, 12)
    v = pi*x**4/24
    # Relative rapidity theta, R = 2x cosh(theta/2).
    # The intersection volume divided by pi*x**4/24 is h.
    q = np.exp(-theta)
    h = q**2*(3-q)/(1+q)

    def J(z):
        return np.minimum(1., np.exp(-z)*np.sqrt(pi*(z+.75)/2))

    # sinh(theta)^2 / (2 cosh(theta/2))^2 = sinh(theta/2)^2.
    angular = J(2*s*x[:, None]*np.cosh(theta/2)) * (dt*np.sinh(theta/2)**2)
    C, D = [], []
    for n in range(17):
        # d^n/dv^n of exponential times polynomial by Leibniz.
        f = sum((-1)**(n-j)*comb(n, j)*a[i]*v**(i-j)/factorial(i-j)
                for i in range(len(a)) for j in range(min(i, n)+1))
        f *= np.exp(-v)/denom
        if n == 0:
            F = 4*pi/s*np.sum(dx*x*x*k1(s*x)*f)
        else:
            Y = np.sum(angular*h**n, axis=1)
            C.append(4*pi/s*np.sum(dx*x*x*np.abs(f)*np.sqrt(Y*(.03*v)**n/factorial(n))))
        D.append(np.sqrt(.03*pi/s**2*np.sum(dx*x*J(2*s*x)*f**2*(.03*v)**n/factorial(n))))
    return F, C[0], sum(C[1:]), sum(D), F + sum(C) + sum(D)


if __name__ == '__main__':
    print('rule s refinement   F  C1  C2+  D  sum')
    for name, a, rates in rules:
        for rate in rates:
            for n in (1, 2):
                print(name, rate, n, *(f'{v:.8f}' for v in check(a, rate, n)))
