"""Independent smooth-volume checks. Run from this directory after radial.py.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I radial_review.py CACHE/cut.npy
"""
import math
import sys

import numpy as np
from scipy.fft import dst
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.special import roots_legendre

RULES = (
    [1, -11.162625, 34.121125, -54.2645, 47.01, -16.704],
    [1, -9.4855703125, 23.463140625, -27.0155703125, 13.553, -7.028, 15.844, -10.331],
)


def unit(n):
    nodes, weights = roots_legendre(n)
    return (nodes + 1) / 2, weights / 2


def model(coeff):
    norm = 3 * sum(v * math.fsum(1/i for i in range(1, j+1))
                   for j, v in enumerate(coeff))

    def f(tau):
        v = (math.pi/24) * tau**4
        return np.exp(-v) * sum(a * v**j / math.factorial(j)
                                for j, a in enumerate(coeff)) / norm
    return f


def renewal(f, R, n):
    # Direct four-volume convolution at a rest receiver, splitting time in half.
    x, w = unit(n)
    worst = 0.
    for t in (.1, .3, .75, 1, 1.75, 2, 3, 4, 6, 8, 10, 12, 14, 16):
        s = (.5*t*x)[:, None]
        r = s*x
        small = np.sqrt(s**2 - r**2)
        large = np.sqrt((t-s)**2 - r**2)
        both = (f(small)*R(large) + f(large)*R(small)) * 4*np.pi*r**2
        integral = w @ (both*s*(.5*t)) @ w
        worst = max(worst, abs(R(t) - f(np.asarray(t)) - integral))
    return worst


def integrated_mean(f, R, n):
    # Spatially integrate the layer residual and the point response separately.
    u, w = unit(n)
    theta = u*np.pi/2

    def space(h, t):
        val = h(t[..., None]*np.sin(theta))*np.sin(theta)*np.cos(theta)**2
        return 2*np.pi**2*t**3*(val @ w)

    left = 4*np.pi/3*u**3
    residual = np.zeros(n)
    for i, t in enumerate(u):
        residual[i] = left[i] - t * (w @ (space(f, t*(1-u))*left*t**3))
    return space(R, np.arange(1, 17)[:, None]-u) @ (residual*w)


def windows(T, centres, block):
    # Integrate the squared observable and the volume, splitting at the turn.
    results = []
    for mid in centres:
        a, b = mid-.625, mid+.625
        pair = block(a, T/2) + block(T/2, b) if a < T/2 < b else block(a, b)
        results.append(np.sqrt(pair[0] / pair[1]))
    return np.asarray(results)


def tube(T, lo, hi, x, w):
    t = (lo + (hi-lo)*x)[:, None]
    aperture = np.minimum(.3 + .4*np.minimum(t, T-t), T-t)
    r = aperture*x
    return t, r, w[:, None]*w*(hi-lo)*aperture*r**2


def mean_windows(n, T, centres, f, R, rad):
    # Integrate over the layer itself, eliminating the angle analytically.
    x, w = unit(n)
    a, y = x[:, None], x[:, None]*x
    tau = np.sqrt(a*a - y*y)
    weight = x*((1-x**4)/4 + x*x*np.log(x))*w
    residual = 1 - 2*np.pi*tau**4*(f(tau[..., None]*x) @ weight)
    weights = y*a*residual*w[:, None]*w
    primitive = CubicSpline(rad, 2*rad*R(rad)).antiderivative()

    def block(lo, hi):
        t, r, measure = tube(T, lo, hi, x, w)
        d = (t[..., None, None]-a)**2
        b = r[..., None, None]
        inside = primitive(np.sqrt(np.maximum(d-(b-y)**2, 0)))
        outside = primitive(np.sqrt(np.maximum(d-(b+y)**2, 0)))
        m = np.pi/r*np.sum((inside-outside)*weights, axis=(-1, -2))
        return np.array([np.sum(measure*m*m), np.sum(measure)])
    return windows(T, centres, block)


def sine_windows(n, T, centres, f, R, eps):
    # Radial sine transforms in space and direct Volterra stepping in time.
    N = 16*n
    r = np.arange(1, N)/n
    t = np.arange(N)/n
    k = np.pi*r*n/16
    q = t[:, None]**2 - r**2
    tau = np.sqrt(np.maximum(q, 0))
    H = (q > 0) + .5*(q == 0)

    def forward(u):
        return dst(r*u, type=1, workers=1)*2*np.pi/(k*n)

    def inverse(v):
        return dst(v*k, type=1, workers=1)/(4*np.pi*16*r)

    def integrate(op, src, i):
        j = min(i, len(src))
        return np.einsum('jk,jk->k', op[i:i-j:-1], src[:j])/n

    # Treat each one-sided trace at t=1 with half weight.
    FL = forward(f(tau[:n+1])*H[:n+1])
    layer = forward(H[:n+1])
    residual = layer.copy()
    for i in range(1, n+1):
        residual[i] = forward(H[i]*(1-inverse(integrate(FL, layer, i))))
    residual[-1] *= .5
    layer[-1] *= .5
    point = R(tau)
    G = forward(H*point)
    K = forward(H*eps*point**2)
    final = np.zeros_like(G)
    source = final.copy()
    source[:n+1] = layer
    for i in range(n, N):
        mean = inverse(integrate(G, residual, i))
        v = inverse(integrate(K, source, i))
        final[i] = (mean**2 + v)*(q[i] > 0)
        source[i] += forward(final[i])*(.5 if i == n else 1.)

    # Cubic interpolation with even reflection at the centre.
    rs = np.r_[-r[1::-1], r]
    spline = RectBivariateSpline(t, rs, np.column_stack([final[:, 1::-1], final]))
    x, w = unit(56)

    def block(lo, hi):
        time, radius, weight = tube(T, lo, hi, x, w)
        values = spline(time, radius, grid=False)
        return np.array([np.sum(weight*values), np.sum(weight)])
    return windows(T, centres, block)


def main(cache):
    ref = np.loadtxt('mean.csv', delimiter=',', skiprows=1)
    cols = np.loadtxt('theory.csv', delimiter=',', skiprows=1)
    arr = np.load(cache, allow_pickle=False)
    if arr.shape != (8001, 2) or not np.isfinite(arr).all():
        raise ValueError('expected the two finite radial.py cuts on [0,16]')
    rad = np.linspace(0, 16, len(arr))
    for i, a in enumerate(RULES):
        f, R = model(a), CubicSpline(rad, arr[:, i])
        print('layers', len(a))
        for n in (128, 256):
            print('axis renewal residual', n, renewal(f, R, n))
        for n in (80, 160):
            error = abs(integrated_mean(f, R, n) - ref[:16, i+1])
            print('space integral max absolute difference', n, max(error))
        for nk, eps, count in ((4200, .03, 8), (6000, .05, 9)):
            T = (24*nk/np.pi)**.25
            rows = cols[(cols[:, 0] == 60) & (cols[:, 1] == len(a)) &
                        (cols[:, 2] == eps) & (cols[:, 3] == nk)]
            centres = 3.125 + 1.25*np.arange(count)
            np.testing.assert_array_equal(rows[:, 4], centres)
            prev = None
            for n in (14, 22, 30):
                val = mean_windows(n, T, centres, f, R, rad)
                print(nk, 'mean', n, 'max relative', max(abs(val/rows[:, 5]-1)),
                      'absolute change', max(abs(val-prev)) if prev is not None else None)
                prev = val
            for n in (20, 40, 60):
                val = sine_windows(n, T, centres, f, R, eps)
                print(nk, 'S0 RMS', n, 'max relative', max(abs(val/rows[:, 6]-1)))


if __name__ == '__main__':
    main(sys.argv[1])
