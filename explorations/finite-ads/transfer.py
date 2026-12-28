"""Numerical checks of TRANSFER.md (NumPy and SciPy). Synthetic inputs only.

Check the signs, factors and smoothing costs before comparing observers.
A spurious tail in the forward data or a non-converging adjoint pairing
would undermine the transfer. No finite grid certifies a minimax theorem.
"""
from math import ceil, gamma, pi, sqrt
import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.special import roots_legendre

# B(x) = exp(1 - 1/(1-x²)) inside (-1,1), zero outside.
# Its m-th derivative is B times P_m/(1-x²)^(2m).
X = Polynomial([0, 1])
U = 1 - X*X
P = [Polynomial([1])]
for j in range(4):
    P.append(U**2 * P[j].deriv() + (4*j*U-2)*X*P[j])


def bump(x, m=0):
    u = np.maximum(1-x*x, 1e-12)
    return np.exp(1-1/u) * P[m](x) / u**(2*m)


def inverse_bump(x, alpha, rule):
    """Left fractional derivative g. The adjoint weight is g(-x) by symmetry."""
    m = ceil(alpha)
    if m == alpha:
        return bump(x, m)
    z, weights = rule
    lo = np.sqrt(np.maximum(x-1, 0))
    hi = np.sqrt(np.maximum(x+1, 0))
    u = lo[..., None] + (hi-lo)[..., None]*(z+1)/2
    return (hi-lo)*np.sum(weights*bump(x[..., None]-u*u, m), axis=-1)/sqrt(pi)


def forward(f, x, alpha, rule):
    """Integrate from -1 using y=x-u² to remove the endpoint singularity."""
    z, weights = rule
    upper = np.sqrt(x+1)
    u = upper[:, None]*(z+1)/2
    g = f(x[:, None]-u*u)
    return upper*np.sum(weights*g*u**(2*alpha-1), axis=1)/gamma(alpha)


def scaled_mean(alpha, k, w):
    # k disjoint data bumps, each between successive sample sites. The
    # physical width is h=w/k, and the centres use s=(x-t)/w. Choose
    # signs by pairing each cell with the adjoint. A common multiplier
    # for the Lipschitz budget would cancel in the observed ratios.
    z, weights = roots_legendre(40)
    centres = (np.arange(k)+.5)/k-.5
    s = centres[:, None] + z/(2*k)
    H = inverse_bump(-s, alpha, roots_legendre(112))
    mass = quad(bump, -1, 1, epsabs=1e-12, epsrel=1e-12)[0]
    pairing = np.sum(abs((H @ (weights*bump(z)))/(2*k)))
    return (w/k)**(1+alpha)*w**(-alpha)*pairing/mass


def smoothing():
    for alpha in (.5, 2., 2.5, 3., 3.5):
        # On and beyond the data support, including exact zeros.
        x = np.array([-.4, 0., .65, 1., 1.25])
        errors = []
        for n in (48, 128, 256, 512):
            rule = roots_legendre(n)
            values = forward(lambda y: inverse_bump(y, alpha, rule), x, alpha, rule)
            errors.append(np.max(abs(values-bump(x))))
        # Test the adjoint pairing with f=phi=B in rescaled coordinates.
        z, weights = rule = roots_legendre(192)
        signal = forward(bump, z, alpha, rule)
        target = quad(lambda t: bump(t)**2, -1, 1, epsrel=1e-12, epsabs=1e-12)[0]
        assert abs(np.dot(weights*inverse_bump(-z, alpha, rule), signal)-target) < 1e-8
        # Fixed mean should gain alpha powers over a point.
        vals = [scaled_mean(alpha, k, 1/16) for k in (16, 32, 64)]
        slopes = np.log2(np.array(vals[:-1])/vals[1:])
        print(f'order {alpha:g}, forward residuals {np.array(errors)}, mean slopes {slopes}')
        assert errors[-1] < 1e-7 and np.all(np.diff(errors) < 0)
        assert abs(slopes[-1]-1-alpha) < .05
        assert abs(scaled_mean(alpha, 64, 1/32)/vals[-1]-.5) < 1e-12


def calibrations():
    # Compact chiral map v and first-order stress. Compare a symmetric
    # difference of the finite entropy against a separate R356 ramp.
    a, r = .45, .25

    def v(y, j=0):
        return bump((y-a)/r, j)*r**(3-j)

    def entropy(x, h):
        return np.log1p(h*(v(x)-v(0))/x)-.5*np.log1p(h*v(x, 1))

    errors = []
    for h in (.04, .02, .01):
        residuals = []
        for x in (.33, .48, .59, .83):
            ramp = quad(lambda t: -(1-t)*(x*t)*v(x*t, 3), 0, 1,
                        epsabs=1e-12, epsrel=1e-12)[0]
            chord = x*(entropy(x, h)-entropy(x, -h))/(2*h)
            residuals.append(abs(chord-x*x*ramp/2))
        errors.append(max(residuals))
    print('CFT versus affine ramp, central difference errors', np.array(errors))
    assert 3.95 < errors[1]/errors[2] < 4.05 and errors[-1] < 1e-6

    # R=b sec(theta) makes the one-sided optical angle integral regular.
    # Independently integrate in squared radius with an Abel endpoint
    # weight. A constant tests normalisation outside the collar class.
    residuals = []
    for x in (.28, .54, .76, 1.):
        b = sqrt(2-x)
        for f in (lambda y: 1., lambda y: bump((y-a)/r)):
            def optical(theta):
                R = b/np.cos(theta)
                return R*R*f(2-R*R)
            angle = 2*quad(optical, 0, np.arccos(b/sqrt(2)), epsabs=1e-12,
                           epsrel=1e-12)[0]
            abel = quad(f, 0, x, weight='alg', wvar=(0, -.5),
                        epsabs=1e-12, epsrel=1e-12)[0]/sqrt(pi)
            residuals.append(abs(angle/(b*sqrt(pi))-abel))
            if f(0) == 1:
                assert abs(abel-2*sqrt(x/pi)) < 1e-12
                assert abs(angle/(2*b*sqrt(pi))-abel) > .1
    print('Lens versus Abel, maximum residual', max(residuals))
    assert max(residuals) < 1e-10


if __name__ == '__main__':
    calibrations()
    smoothing()
