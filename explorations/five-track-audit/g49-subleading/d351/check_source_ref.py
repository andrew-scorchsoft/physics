"""D351 SOURCE referee checks. Run with Python, NumPy and SciPy."""
import numpy as np
from scipy.special import roots_legendre, expit

# Independent Gauss quadrature and circular mode sums.
nodes, weights = roots_legendre(120)
s, weights = (1 + nodes) / 2, weights / 2


def close(result, target, eps=2e-12):
    assert np.max(abs(result - target)) < eps, (result, target)


def mixed_singlet(y):
    # a=-c. The two dotted assignments have powers 0 and 1 at y=0.
    return -sum(y**k / (y - 1) for k in (0, 1))


def compact(side):
    # x in [1/3,2/3]. S -> A means moving a quarter-weight pair B -> A.
    x = (1 + s) / 3
    t = x / (1 - x)
    w = weights / (3 * np.pi * np.sqrt(x * (1 - x)))
    hor = w @ ((mixed_singlet(.5) + mixed_singlet(-2*t)
                - mixed_singlet(2.) - mixed_singlet(-t/2))/4)
    # Follow y and its cyclic image. Integrate the differentiated OPE instead
    # of using the xi-eta endpoint difference. side = +1 or -1 for each half.
    k = -np.log(2.) + side * 1j * np.pi
    y = 1 + np.exp(k*s)
    dy = k * (y - 1)
    z = -t[:, None] / y
    dz = -z * dy / y
    vertical = w @ (-(dy/(y-1)**2 + dz/(z-1)**2) / 2) @ weights
    exact = 2*np.sqrt(2)/np.pi * np.arctan(1/3)
    close(hor, exact)
    close(vertical, -exact)
    print(f'compact, side {side:+d}  strip {hor:.15f}  wall {vertical:.15f}')


def collar(a, end):
    # Direct X_0 averages on the two different orientation-preserving maps.
    q = end * s[:, None]**2
    w = np.sqrt(q) * np.exp(2j*np.pi*np.arange(64)/64)
    z = (2*a+w)/(2*a-w)
    d = (4*a*a-q)/(4*a*a+q)
    left = 1 - 1/(d*z)
    right = d/(d-z)
    # K dt after q=end*s^2 on either collar, in positive orientation.
    measure = 2*np.sqrt(end)/(np.pi*a*(1+q[:, 0]/(4*a*a)))
    values = np.array([(weights*measure) @ np.mean(mixed_singlet(y), axis=1)
                       for y in (left, right)])
    angle = 2*np.arctan(np.sqrt(end)/(2*a))
    close(values, np.array([1., -1.]) * (4*np.sin(angle)-2*angle)/np.pi)


def displaced(a, ql, qr, h):
    """Integrate each unit residue separately. Subtract in q before integration."""
    L = 2*np.log(a)

    def edge(cut):
        q = cut * s**4
        v = q / (4*a*a)
        x = 4*v/(1+v)**2
        # d log(x)/d log(q) times regular part of the two mixed radii.
        logfactor = np.log1p(-v) - (1+2*h)*np.log1p(v)
        w = 4*weights*np.exp(-2*L*h)*q**h/s
        same = w @ np.expm1(logfactor)
        other = w @ (np.exp(logfactor)*x/(1-x))
        # The omitted short slice of the projected propagator is still retained.
        short = (1-cut)*np.exp(-2*L*h)*(weights @ ((cut+(1-cut)*s)**(h-1)))
        b = 4*np.sqrt(cut)*a/(4*a*a+cut)
        return b*b, np.array([same-short, other])

    xl, l = edge(ql)
    xr, r = edge(qr)
    x = xl + (1-xl-xr)*s
    # Positive smooth interpolation, with all boundary jets matched.
    beta = expit(1/(1-s) - 1/s)
    logr = (1-beta)*np.log(x) + beta*np.log1p(-x) - L
    centre = ((1-xl-xr)*weights*np.exp(h*logr)) @ np.column_stack((1/x, 1/(1-x)))
    return l+r[::-1]+centre


for half in (+1, -1):
    compact(half)

for alpha, qleft, qright in ((2.5, .29, .94), (3.75, .81, .57), (5., 1., 1.)):
    for qcut in (qleft, qright):
        collar(alpha, qcut)
    hs = .001/2**np.arange(4)
    samples = np.array([displaced(alpha, qleft, qright, h) for h in hs])
    # Extrapolate a cubic to h=0. Repeat with both stub factors wrongly omitted.
    extrap = np.array([-1., 14., -56., 64.])/21.
    length = 2*np.log(alpha)
    wrong = samples + (np.expm1(-2*length*hs)/hs)[:, None]
    close(extrap @ samples, length, 1e-10)
    close(extrap @ wrong, -length, 1e-10)
    print(f'alpha {alpha}  separate finite residues', extrap @ samples,
          '  omitted stubs', extrap @ wrong)
print('PASS both vertical paths, two Ramond contours and displaced pole tests')
