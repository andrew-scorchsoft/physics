"""D94 compact difference. Two checks for orthogonal axes, point events.
Run python numeric_closed.py. Frequencies in units Omega = Lambda = 1.
"""
from collections import Counter
from itertools import product
from math import pi, log, sqrt
import numpy as np
from scipy.special import roots_legendre, sici
from scipy.stats import qmc

# Directions ±x and ±y. The product of translations acts on each event.
LEGS = np.array([[1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1]])
EVENTS = [(bits @ LEGS, (-1)**sum(bits)) for bits in product((0, 1), repeat=4)]
COEFF = Counter()
for pos, sign in EVENTS:
    for pos2, sign2 in EVENTS:
        COEFF[tuple(pos - pos2)] += sign*sign2
assert sum(COEFF.values()) == 0


def spectrum(L, gamma=1., power=16):
    """Pair-frame directions by Sobol. Sum all pairs of translated events."""
    a, b = qmc.Sobol(2, scramble=True, seed=194).random_base2(power).T
    z = 2*a - 1
    x, y = np.sqrt(1-z*z)*np.array([np.cos(2*pi*b), np.sin(2*pi*b)])
    weight = (2/pi) * z*z / ((1-x*x)*(1-y*y))  # W dOmega / Gs, sphere mean
    d = gamma + sqrt(gamma*gamma-1)*z
    hi, lo = L*np.minimum(1., 1/d), 1/(5*gamma*d)  # T = 5 gamma L
    terms = 0.
    for (t, dx, dy), coeff in COEFF.items():
        if (t, dx, dy) == (0, 0, 0):
            terms += coeff*np.log(hi/lo)
        elif (t, dx, dy) > (0, 0, 0):
            freq = abs(t - dx*x - dy*y)
            terms += 2*coeff*(sici(hi*freq)[1] - sici(lo*freq)[1])
    return np.mean(terms*weight)


def direct(L, gamma=1., order=64):
    """TT sum in pair frame with direct radial Gauss quadrature of four factors."""
    # Reflect x,y into the first quadrant and split at z=0.
    u, w = roots_legendre(order)
    z = np.r_[-(1+u)/2, (1+u)/2][:, None]
    phi = (1+u)*pi/4
    weights = np.r_[w, w][:, None]*w/8
    r = np.sqrt(1-z*z)
    c, s = np.cos(phi), np.sin(phi)
    fields = []
    for x, y in [(c, -s), (s, c)]:
        fields.append(sqrt(2)*(z*x+1j*y)**2/((z*x)**2+y*y))
    tt = abs(fields[0]-fields[1])**2 / (4*pi)
    d = gamma + sqrt(gamma*gamma-1)*z
    hi, lo = L*np.minimum(1., 1/d), 1/(5*gamma*d)
    v, weights_v = roots_legendre(max(48, int(3*L)))
    total = 0.
    for t, wt in zip(v, weights_v):
        phase = lo + (hi-lo)*(1+t)/2
        p = 1.
        for dot in (r*c, r*s, -r*c, -r*s):
            p *= 4*np.sin(phase*(1-dot)/2)**2
        total += wt*np.sum(weights*tt*p*(hi-lo)/(2*phase))
    return total


if __name__ == '__main__':
    print("constant contribution from all event pairs", COEFF[(0, 0, 0)])
    assert COEFF[(0, 0, 0)] == 18
    print("L   gamma   event sum   direct radial, both Gamma/(Gs)")
    for L, gamma in [(10, 1), (10, 8), (10, 100), (30, 1)]:
        a, b = spectrum(L, gamma), direct(L, gamma)
        print(f"{L:2}   {gamma:3}   {a:12.8f}   {b:12.8f}")
        assert abs(a-b) < 0.003
    # At fixed gamma the leading slope should be 18 A/(Gs).
    a = spectrum(1e3)
    b = spectrum(1e9)
    slope = (b-a)/log(1e6)
    expected = 18*2*log(2)/pi
    print("observed slope and target", slope, expected)
    assert abs(slope-expected) < 0.001
