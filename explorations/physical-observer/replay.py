"""Independent scalar replay and integer enclosure. Python 3.12, NumPy, SciPy."""
import json
import math
import random
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.linalg import sqrtm
from scipy.stats import binom

source = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('experiment.txt')
groups = {}
for line in source.read_text().splitlines():
    row = json.loads(line)
    groups.setdefault(row.pop('case'), []).append(row)
assert {k: len(v) for k, v in groups.items()} == dict(
    packet=480, allocation=3, clock=20, marker=8, summary=1)
tol = 2e-9
err = []


def compare(x, y):
    err.append(float(abs(x-y)))
    assert err[-1] <= tol, (x, y)


for row, r in zip(groups["allocation"], (144, 576, 2304), strict=True):
    assert row['r'] == r
    # Independent rational recursion, no factorials or binomial pmf.
    weights = [Fraction(1, 2**r)]
    for j in range(r):
        weights.append(weights[-1]*(r-j)/(j+1))
    assert sum(weights) == 1
    size = (r+1)*r*r
    mult = [r*r//2 + int(size*w/2) for w in weights]
    unused = size-sum(mult)
    peak = max(w/(n+(unused+r-i)//(r+1))
               for i, (w, n) in enumerate(zip(weights, mult)))
    assert peak <= Fraction(2, size) and peak < max(weights)/r**2
    compare(math.sqrt(peak), row['refined'])
    compare(math.sqrt(max(weights))/r, row['equal'])
    for n in [math.isqrt(r)//3, 5*math.isqrt(r)//12]:
        end = 1+3*n/math.isqrt(r)
        tag = r, end
        data = [z for z in groups["packet"] if (z['r'], z['end']) == tag]
        points = 1+np.arange(n+1)*(end-1)/n
        rng = random.Random(292612+r+100*int(4*(end-1)))
        cuts = [1+i*(end-1)/(4*n) for i in range(4*n+1)]
        cuts += [1+rng.random()*(end-1) for i in range(37)]
        # Schur square root on the scalar kernel instead of diagonalising
        # an explicit wave function Gram matrix.
        kernel = np.cos(np.subtract.outer(points, points)*np.pi/8)**r
        cross = np.cos(np.subtract.outer(points, cuts)*np.pi/8)**r
        weights_on_grid = abs(np.linalg.solve(sqrtm(kernel), cross))**2
        diag = np.sum(weights_on_grid**2, axis=0)
        band = diag.copy()
        for off in (1, 2):
            band += 2*np.sum(weights_on_grid[off:]*weights_on_grid[:-off], axis=0)
        for z, a, p0, p2 in zip(data, cuts, diag, band, strict=True):
            compare(z['a'], a)
            compare(z['p0'], p0)
            compare(z['p2'], p2)
        print(f"r={r} end={end:g} cuts={len(cuts)} min0={min(diag):.9f} min2={min(band):.9f}")
        assert min(band) > .80 and min(diag) < .65

ports = {(z['L'], z['m'], z['s']): z['d'] for z in groups['clock']}
for length in [32, 128]:
    for m in [3*length//4, 7*length//8]:
        for s in [2/3, 3/4, 5/6, 1, 13/12]:
            compare(ports[length, m, s], binom.cdf(length-m, length, math.cos(math.pi*s/2)**2))
        print(f"L={length} port={m} d(5/6)={ports[length, m, 5/6]:.12f}")
        assert abs(ports[length, m, 1]-1) < tol
assert ports[128, 96, 5/6] > 63/64

# Monotone binomial tail, sin²(5π/12)=(2+√3)/4. Integer interval.
q = 10**9
a = math.isqrt(3*q*q)
assert a*a < 3*q*q < (a+1)**2


def numerator(v):
    return sum(math.comb(128, k)*(2*q+v)**k*(2*q-v)**(128-k) for k in range(112, 129))


den = (4*q)**128
bounds = numerator(a), numerator(a+1)
assert bounds[0]*64 > 63*den
assert [x*10**10//den for x in bounds] == [9946473704, 9946473706]
print("P51 FAILED: 0.9946473704 < d(128,112,5/6) < 0.9946473707, both endpoints above 63/64.")
for z in groups['marker']:
    k = 1 if z['K'] == 'copy' else z['K']
    compare(z['miss'], Fraction(64**k+z['M']-1, z['M']*64**k))
summary, = groups['summary']
assert summary['failures'] == [['port', [128, 112, 5/6]]]
assert summary['worst'] <= tol
print(f"Replay agrees with the frozen run including its failed forecast. Max difference {max(err):.3g}.")
