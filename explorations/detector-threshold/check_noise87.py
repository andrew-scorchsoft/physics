"""D87. Numerical checks of NOISE87.md in the limiting Gaussian experiment."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import betaincinv, roots_legendre

C = 2 * 1.259323972   # gamma/2 for R=4 and |b|=1
CUTS = np.array([.2156, .2350, .2498, .2640, .2792, .2966, .3188, .3524])
A0 = .52


def unit(order):
    x, h = roots_legendre(order)
    return (x+1)/2, h/2


def pulse(x):
    return np.exp(-4*np.log(.25-x*x)**2)


def grid(q, order, reverse):
    # Integrate over Q>q. Symmetry folds all quadrants onto the positive one.
    t, u = unit(order)
    norm = (.5*(u @ pulse(.5*t)))**2
    if reverse:
        low = .5*np.sqrt(q)
        z = low+(.5-low)*t**2
        high = np.sqrt(z*z-q/4)[:, None]
        y = high*t
        h = (2*(.5-low)*t*u*pulse(z))[:, None] * high*u*pulse(y)
        z = z[:, None]
    else:
        high = .5*np.sqrt(1-q)
        y = high*t
        low = np.sqrt(y*y+q/4)[:, None]
        z = low+(.5-low)*t
        h = (high*u*pulse(y))[:, None] * (.5-low)*u*pulse(z)
        y = y[:, None]
    return C*4*(z*z-y*y), h/norm


def disc_variances(order, reverse):
    # Unit peak on each bump first. Rescale by the same factor after
    # L2 normalisation so the smallest-mass pair still has peak one.
    t, u = unit(order)
    norm = (u @ pulse(.5*t))**2
    if reverse:
        r = t[:, None]
        y, z = r*np.cos(2*np.pi*t), r*np.sin(2*np.pi*t)
        h = 2*np.pi*r*u[:, None]*u
    else:
        y = (2*t-1)[:, None]
        z = (2*t-1)*np.sqrt(1-y*y)
        h = 4*np.sqrt(1-y*y)*u[:, None]*u
    h *= 2*.02**2*np.exp(2-2/(1-y*y-z*z))/norm
    data = []
    for i in (-.105, -.035, .035, .105):
        for j in (.31, .365):
            a, b = .02*y+i, .02*z+j
            w = C*4*(b*b-a*a)
            wt = h*pulse(a)*pulse(b)
            data.append([np.sum(wt*np.exp(s*w)) for s in (1, -1, 0)])
    data = np.array(data)
    return data[:, :2]*data[:, 2].min()/data[:, 2, None]


def accuracy(v):
    # v contains the two total variances of each pair under the positive sign.
    d = (v[:, 0]-v[:, 1])**2 / (4*v[:, 0]*v[:, 1])
    def integrand(x):
        return np.exp(-.5*np.sum(np.log1p(d/np.cos(x)**2)))
    return 1-quad(integrand, 0, np.pi/2, epsabs=1e-13, epsrel=1e-13)[0]/np.pi


def check_decision(v):
    # Invert the characteristic function of the log likelihood under +,
    # independently of the square-root product of the two densities.
    r = v[:, 0]/v[:, 1]
    def integrand(x):
        return np.imag(np.prod((1-1j*x*(r-1))**-.5 *
                               (1+1j*x*(1-1/r))**-.5))/x
    p = .5 + quad(integrand, 0, np.inf, epsabs=1e-12, epsrel=1e-12)[0]/np.pi
    assert abs(p-accuracy(v)) < 1e-10


def envelope(w, B):
    # Root in t=tanh(a) by bisection. The proof gives uniqueness.
    d = np.log1p(B*np.sinh(A0)**2)
    R = np.tanh(w)
    low, high = np.full_like(w, np.tanh(A0)), R
    for _ in range(44):
        t = (low+high)/2
        z = B*t*t/(1-t*t)
        up = 2*z*(1-t/R)/((1+z)*(1-t*t)) > np.log1p(z)-d
        low = np.where(up, t, low)
        high = np.where(up, high, t)
    return np.sinh(w)*(1/t-1/R)*(np.log1p(z)-d)


def check_maximum():
    for B in (1., 1.2, 10., 1.e6):
        for w in np.linspace(.53, C, 24):
            def loss(a):
                delta = np.log((1+B*np.sinh(a)**2)/(1+B*np.sinh(A0)**2))
                return -delta*np.sinh(w-a)/np.sinh(a)
            res = minimize_scalar(loss, bounds=(A0, w), method="bounded",
                                  options={"xatol": 1e-13})
            assert abs(res.fun+envelope(w, B)) < 1e-10


def ceiling(order, reverse):
    x, u = unit(order//2)
    if reverse:
        # tan(theta)=x/(1-x), including the angular measure dtheta/pi.
        B = 1+(x/(1-x))**2
        u /= np.pi*(x*x+(1-x)**2)
    else:
        B = np.cos(np.pi*x/2)**-2
        u /= 2
    w, h = grid(A0/C, order, reverse)
    d = np.log1p(B*np.sinh(A0)**2)
    M = np.array([np.sum(h*envelope(w, b)) for b in B])
    def bound(sd):
        return 1-u @ np.exp(-.5*(8*d+M/sd**2))
    return brentq(lambda sd: bound(sd)-.95, .001, .02), bound(.0097)


def thresholds(order, reverse):
    x = betaincinv(4, 4, .95)
    a = .5*np.log(x/(1-x))
    w, h = grid(a/C, order, reverse)
    sd = np.sqrt(np.sum(h*np.sinh(w-a))/(8*np.sinh(a)))
    limit = np.array([np.sum(h*np.exp(s*w))/8 for s in (1, -1)])
    equal = np.tile(limit+sd**2, (8, 1))
    assert abs(accuracy(equal)-.95) < 1e-11
    check_decision(equal)
    def tail(q):
        w, h = grid(q, order, reverse)
        return [np.sum(h*np.exp(s*w)) for s in (1, -1)]
    strips = -np.diff(np.array([tail(q) for q in CUTS]+[[0., 0.]]), axis=0)
    discs = disc_variances(order, reverse)
    result = [sd]
    for design in (strips, discs):
        root = brentq(lambda s: accuracy(design+s*s)-.95, 0, .1, xtol=1e-16)
        check_decision(design+root*root)
        result.extend([root, accuracy(design+.0096**2), accuracy(design+1e-20)])
    return np.array(result+list(ceiling(order, reverse)))


if __name__ == "__main__":
    check_maximum()
    values = thresholds(64, False)
    repeat = thresholds(96, True)
    np.testing.assert_allclose(values, repeat, rtol=2e-8, atol=2e-14)
    print("Balanced SD, strip SD and success at .0096 and 1e-10,")
    print("disc SD and success at .0096 and 1e-10, ceiling SD and bound at .0097")
    for x, y in zip(values, repeat):
        print(f"{x:.12g}   {y:.12g}")
