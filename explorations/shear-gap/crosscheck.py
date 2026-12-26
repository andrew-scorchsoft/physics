"""Independent floating-point checks. Uses adaptive quadrature, no interval series."""
import csv
from math import log, exp, expm1
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

S = .24
s1, s2, s3 = -log(.7), -log(.07), -log(.3)


def integral(fn, a, b, **kwargs):
    return quad(fn, a, b, epsabs=2e-13, epsrel=2e-13, **kwargs)[0]


def X(s):
    return -expm1(-s)


def mock(s):
    return X(s)+.8*X(s)**3


def time(curve, a, b):
    return integral(lambda s: curve(s)**(-2/3)/3, a, b)


tau1 = integral(lambda t: t*t/mock(t**3)**(2/3), 0, s1**(1/3))
dt = time(mock, s1, s2)


def upper():
    early, late, areas, charges = [], [], [], []
    with Path(__file__).with_name('candidates.csv').open() as fp:
        rows = list(csv.reader(fp))[1:]
    for j, row in enumerate(rows):
        i = int(row[0])
        p, y = map(float, row[1:])
        k = 1-p
        low = max(0, i/10000)
        high = (i+1)/10000 if 0 <= i < 60 else S
        d0 = 0 if i in (-1, 60) else (.087 if j % 2 else .0918)
        split = high/d0 if d0 else S

        def baseline(s):
            if s <= split:
                return X(s)
            return X(split)+exp(-split)*X((1-d0)*(s-split))/(1-d0)

        K = exp(low)*((1-5*p/3)/k+5*exp(-S)*low/3)

        def comparison(s):
            return y*(1-exp(-k*s)/K)

        prefix = integral(lambda t: t*t/baseline(t**3)**(2/3), 0, S**(1/3),
                          points=[split**(1/3)])
        early.append(tau1-prefix-time(comparison, S, s1))
        late.append(time(comparison, s1, s2)-dt)
        if j > 0 and (j % 2 == 0 or i == 60):
            areas.append(y**(-2/3))
            charges.append(p/k)
    print('time margins', min(early), min(late))
    print('area ceiling and charge floor', max(areas), min(charges))
    assert len(areas) == 61 and min(early+late) > 1e-7
    assert max(areas) < .7509 and min(charges) > .1014


def pair(d, centre, jump, expected):
    # Use r as integration variable throughout and find each reading by
    # inverting the depth integral. This does not use the S primitive.
    k = 1-d
    for i in (-1, 1):
        for j in (-1, 1):
            b = centre + i*1e-7
            q = jump + j*3e-7
            F = 1-b*(1-.75*d)

            def weight(r):
                if r < 1:
                    return 1/(1-b*r**3*(1-.75*d*r))
                return 1/(q*F-b*k*(r**3-1))

            def duration(s):
                def residual(r):
                    return integral(lambda t: 3*b*t*t*weight(t), 0, r, points=[1])-s
                stop = (1+q*(F-.05)/(b*k))**(1/3)
                radius = brentq(residual, 1, stop, xtol=1e-14)
                return b**(1/3)*integral(weight, 0, radius, points=[1])

            t, w, third = duration(s1)-tau1, duration(s2)-tau1-dt, duration(s3)
            print('slope, corner, time errors, third time', d, i, j, t, w, third)
            assert i*t > 1e-9 and -j*w > 1e-9
            assert expected < third < expected+.0001


if __name__ == '__main__':
    upper()
    pair(.1066, .21795121144713, 1.48499142079679, 1.0978)
    pair(.4, .25818822331262, 1.23189507501950, 1.1098)
