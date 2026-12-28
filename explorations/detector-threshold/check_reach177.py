"""Run from any directory with Python 3.10+ and g++ (C++17 with __int128)."""
from fractions import Fraction as F
from math import comb, lcm, expm1, log
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

N = 64
powers = ((74, 1), (87, -2), (100, 1))
common = lcm(*range(3, 204, 2))


def primitive(i):
    # Integral of W on [0,i/N] by binomial expansion.
    total = 0
    for n, weight in powers:
        for j in range(n+1):
            k = 2*j+3
            total += weight * (-1)**j * comb(n, j) * (common//k) * i**k * N**(203-k)
    return F(total, common*N**203)


def beta(n):
    value = F(1, 3)
    for j in range(1, n+1):
        value *= F(2*j, 2*j+3)
    return value


def moments():
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'reach'
        run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra',
             str(Path(__file__).with_name('reach177.cpp')), '-o', str(exe)], check=True)
        rows = check_output([exe], text=True).splitlines()
    assert len(rows) == N
    sums = [F(0)]*7
    prev = F(0)
    for i, row in enumerate(rows):
        idx, *vals = map(int, row.split())
        assert idx == i and len(vals) == 7 and min(vals) >= 0
        now = primitive(i+1)
        assert now > prev
        for j, value in enumerate(vals):
            sums[j] += (now-prev)*value
        prev = now
    assert prev == sum(weight*beta(n) for n, weight in powers)
    return [8*v/(10**6*N**(3+d)) for v,d in zip(sums, (0,2,4,2,4,4,4))]


if __name__ == '__main__':
    m, a2, a4, b2, b4, bc, ab = moments()
    print('M, A2, A4, B2, B4, B2C2, A2B2', *map(float, (m,a2,a4,b2,b4,bc,ab)))
    r = F(101, 100)
    bound = r**4*m + 6*r*r*max(a2,b2) + 2*max(a4,b4,3*bc,3*ab)
    print('moment bound', float(bound))
    H = F(175, 10**6)
    assert bound <= H
    ceilings = (37067, 5634, 2148, 16130, 18325, 6250, 2252)
    assert all(v*10**9 <= k for v,k in zip((m,a2,a4,b2,b4,bc,ab), ceilings))
    for pairs, cap in zip((10**6,10**8,10**9), (5047,5468,6449)):
        x = pairs*H/1996000
        assert x-x*x/2+x**3/6 < (F(cap,5000)-1)**2
        print(pairs, 0.5+0.5*(-expm1(-pairs*1e-6*float(H)/1.996))**0.5)
    x = 18900000000*H/1996000
    term = lower = F(1)
    for k in range(1,12):
        term *= -x/k
        lower += term
    assert lower > F(19,100)
    print('95% pairs', -log(0.19)*1.996e6/float(H))
